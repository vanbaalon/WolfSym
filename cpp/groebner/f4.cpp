#include "groebner/f4.hpp"
#include "groebner/f4_impl.hpp"

#include <algorithm>
#include <cstring>
#include <exception>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_set>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "core/error.hpp"

namespace wolfsymb::gb {

namespace {

using namespace detail;

// ---------------------------------------------------------------- multi-modular driver




// Chinese remaindering of the bases modulo the accepted primes.
// ---------------------------------------------------------------- aligned images and lifting


// The learned structure: per element, the exponents of its terms (decreasing).
struct Layout {
    std::vector<std::vector<std::vector<uint32_t>>> exps;
    std::vector<std::map<std::vector<uint32_t>, uint32_t>> index;
    Layout() = default;
    explicit Layout(const std::vector<ModPoly>& g) {
        for (const ModPoly& f : g) {
            exps.emplace_back();
            index.emplace_back();
            for (const ModTerm& t : f) {
                index.back().emplace(t.exp, (uint32_t)exps.back().size());
                exps.back().push_back(t.exp);
            }
        }
    }
    // A basis with this structure (same leading monomials, terms within the supports).
    bool align(const std::vector<ModPoly>& g, Aligned& out) const {
        if (g.size() != exps.size()) return false;
        out.assign(g.size(), {});
        for (size_t k = 0; k < g.size(); ++k) {
            if (g[k].empty() || g[k][0].exp != exps[k][0]) return false;
            out[k].assign(exps[k].size(), 0);
            for (const ModTerm& t : g[k]) {
                auto it = index[k].find(t.exp);
                if (it == index[k].end()) return false;
                out[k][it->second] = t.coeff;
            }
        }
        return true;
    }
};

// The replay modulo p as aligned arrays (throws TraceMismatch).
Aligned replay_aligned(const std::vector<QPoly>& input, const Trace& trace, uint32_t p, uint32_t sqrt_m1) {
    if (input.size() != trace.inputs.size()) throw TraceMismatch();
    std::vector<std::vector<uint32_t>> aligned(input.size());
    for (size_t i = 0; i < input.size(); ++i) {
        std::map<std::vector<uint32_t>, uint32_t> byexp;
        for (const Term& t : input[i]) {
            uint32_t& slot = byexp[t.exp];
            slot = (uint32_t)(((uint64_t)slot + mod_coeff(t.coeff, p, sqrt_m1)) % p);
        }
        for (auto it = byexp.begin(); it != byexp.end();)  // terms that cancel
            it = it->second ? std::next(it) : byexp.erase(it);
        const auto& sup = trace.inputs[i];
        if (byexp.size() != sup.size()) throw TraceMismatch();
        for (const auto& e : sup) {
            auto it = byexp.find(e);
            if (it == byexp.end()) throw TraceMismatch();
            aligned[i].push_back(it->second);
        }
    }
    Replayer R(trace, p);
    auto res = R.run(std::move(aligned));
    Aligned out(res.size());
    for (size_t k = 0; k < res.size(); ++k) {
        const auto& sup = trace.final_supports[k];
        out[k].assign(sup.size(), 0);
        size_t j = 0;
        for (auto& [c, v] : res[k]) {
            while (j < sup.size() && sup[j] < c) ++j;
            if (j == sup.size()) throw TraceMismatch();
            out[k][j] = v;
        }
    }
    return out;
}

struct Img {
    uint32_t p = 0;
    Aligned re, im;  // im: Gaussian input only
};

bool same_mod(const std::vector<QPoly>& q, const std::vector<ModPoly>& g, uint32_t p, uint32_t s) {
    if (q.size() != g.size()) return false;
    for (size_t k = 0; k < q.size(); ++k) {
        std::map<std::vector<uint32_t>, uint32_t> a, b;
        for (const Term& t : q[k]) {
            if (fmpz_fdiv_ui(fmpq_denref(t.coeff.re()), p) == 0 || fmpz_fdiv_ui(fmpq_denref(t.coeff.im()), p) == 0) return false;
            uint32_t c = mod_coeff(t.coeff, p, s);
            if (c) a[t.exp] = c;
        }
        for (const ModTerm& t : g[k]) b[t.exp] = t.coeff;
        if (a != b) return false;
    }
    return true;
}

// A square root of -1 modulo p (p = 1 mod 4).
uint32_t gaussian_sqrt_m1(uint32_t p) {
    return (uint32_t)n_sqrtmod(p - 1, p);
}

// Real and imaginary parts from the embeddings i -> s (a) and i -> -s (b).
void combine(Img& img, const Aligned& a, const Aligned& b, uint32_t p, uint32_t s) {
    uint64_t inv2 = n_invmod(2, p), inv2s = n_invmod((2ull * s) % p, p);
    img.re.assign(a.size(), {});
    img.im.assign(a.size(), {});
    for (size_t k = 0; k < a.size(); ++k) {
        img.re[k].resize(a[k].size());
        img.im[k].resize(a[k].size());
        for (size_t j = 0; j < a[k].size(); ++j) {
            img.re[k][j] = (uint32_t)(((uint64_t)a[k][j] + b[k][j]) % p * inv2 % p);
            img.im[k][j] = (uint32_t)(((uint64_t)a[k][j] + p - b[k][j]) % p * inv2s % p);
        }
    }
}

}  // namespace

std::vector<ModPoly> groebner_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats,
                                  bool monte_carlo) {
    if (p < 3 || p >= (1u << 31) || !n_is_prime(p)) throw UnsupportedDomainError("groebner: the modulus must be a prime below 2^31");
    bool fglm = lex_via_fglm(order, nvars);
    if (fglm) return run_mod_target(input, nvars, order, p, nullptr, default_threads(), 0, monte_carlo, fglm);
    return run_mod(input, nvars, order, p, stats, nullptr, nullptr, default_threads(), 0, monte_carlo);
}

std::vector<QPoly> groebner_q(const std::vector<QPoly>& input, int nvars, OrderSpec order, const QOptions& opt) {
    // Integer inputs: each polynomial times the lcm of its denominators (real and imaginary parts).
    std::vector<QPoly> in;
    std::vector<Z> coeffs;
    bool gaussian = false;
    for (const QPoly& q : input) {
        fmpz_t L;
        fmpz_init_set_ui(L, 1);
        for (const Term& t : q) {
            fmpz_lcm(L, L, fmpq_denref(t.coeff.re()));
            fmpz_lcm(L, L, fmpq_denref(t.coeff.im()));
        }
        QPoly z;
        fmpq_t re, im;
        fmpq_init(re);
        fmpq_init(im);
        for (const Term& t : q) {
            if (t.coeff.is_zero()) continue;
            fmpq_mul_fmpz(re, t.coeff.re(), L);
            fmpq_mul_fmpz(im, t.coeff.im(), L);
            gaussian = gaussian || !fmpq_is_zero(im);
            z.push_back({t.exp, Num(re, im)});
            for (const fmpq* part : {(const fmpq*)re, (const fmpq*)im})
                if (!fmpq_is_zero(part)) {
                    Z c;
                    fmpz_set(c.v, fmpq_numref(part));
                    coeffs.push_back(c);  // a prime dividing an input coefficient is skipped
                }
        }
        fmpq_clear(re);
        fmpq_clear(im);
        fmpz_clear(L);
        if (!z.empty()) in.push_back(std::move(z));
    }
    if (in.empty()) return {};

    int threads = opt.threads > 0 ? opt.threads : default_threads();
    ulong next = (1ul << 31) - 1;  // a prime
    auto take_prime = [&]() {
        while (true) {
            ulong p = next;
            do next -= 2; while (!n_is_prime(next));
            if (gaussian && p % 4 != 1) continue;  // F_p needs a square root of -1
            bool bad = false;
            for (const Z& c : coeffs)
                if (fmpz_fdiv_ui(c.v, p) == 0) { bad = true; break; }
            if (!bad) return (uint32_t)p;
        }
    };
    auto sqrt_m1 = [&](uint32_t p) { return gaussian ? gaussian_sqrt_m1(p) : 0u; };

    QStats local;
    QStats& st = opt.stats ? *opt.stats : local;
    bool fglm = lex_via_fglm(order, nvars);  // cleared when the learning prime finds positive dimension
    // A basis modulo p in the requested order (ok: FGLM applied as decided when learning).
    auto run_target = [&](uint32_t p, uint32_t s, int th, bool mc, Trace* rec, bool& ok) {
        bool want = fglm, used = fglm;
        std::vector<ModPoly> g = run_mod_target(in, nvars, order, p, rec, th, s, mc, used);
        ok = used == want;
        return g;
    };
    Trace trace;
    Layout layout;
    Lift lift_re, lift_im;
    long good = 0, bad = 0;  // images that fit the learned structure, and those that do not
    std::atomic<long> fallbacks{0};  // full runs in place of a replay (worker threads)

    // The image modulo p under i -> s, aligned: a replay, or a full run mapped onto the layout.
    auto aligned_one = [&](uint32_t p, uint32_t s, Aligned& out, int inner_threads) {
        try {
            out = replay_aligned(in, trace, p, s);
            if (!fglm && !trace.homogenized) return true;
            std::vector<ModPoly> lex;
            if (!fglm_replayed(trace, out, nvars, p, lex)) throw TraceMismatch();
            return layout.align(lex, out);
        } catch (const TraceMismatch&) {
            ++fallbacks;
            bool ok;
            std::vector<ModPoly> g = run_target(p, s, inner_threads, true, nullptr, ok);
            return ok && layout.align(g, out);
        }
    };
    auto image = [&](uint32_t p, Img& img, int inner_threads) {
        img.p = p;
        uint32_t s = sqrt_m1(p);
        Aligned a;
        if (!aligned_one(p, s, a, inner_threads)) return false;
        if (!gaussian) { img.re = std::move(a); return true; }
        Aligned b;
        if (!aligned_one(p, p - s, b, inner_threads)) return false;
        combine(img, a, b, p, s);
        return true;
    };
    auto add = [&](std::vector<Img>& imgs) {
        double tl = now();
        std::vector<const Aligned*> re, im;
        std::vector<uint32_t> ps;
        for (auto& g : imgs) {
            re.push_back(&g.re);
            im.push_back(&g.im);
            ps.push_back(g.p);
        }
        lift_re.add_batch(re, ps, threads);
        if (gaussian) lift_im.add_batch(im, ps, threads);
        st.t_lift += now() - tl;
    };
    // Learning run on prime p: the trace, the layout and the lifts start over.
    auto learn = [&](uint32_t p) {
        double t0 = now();
        trace = Trace();
        lift_re = Lift();
        lift_im = Lift();
        good = bad = 0;
        // Exact elimination: Monte-Carlo combinations would make every replayed row a dense
        // combination of many rows (replays dominate; the learning run gains little).
        fglm = lex_via_fglm(order, nvars);  // cleared on positive dimension
        std::vector<ModPoly> g0 = run_mod_target(in, nvars, order, p, &trace, threads, sqrt_m1(p), false, fglm);
        double tla = now();
        layout = Layout(g0);
        st.t_layout += now() - tla;
        std::vector<Img> first(1);
        first[0].p = p;
        Aligned a;
        layout.align(g0, a);
        bool ok = true;
        if (gaussian) {
            Aligned b;
            uint32_t s = sqrt_m1(p);
            ok = aligned_one(p, p - s, b, threads);
            if (ok) combine(first[0], a, b, p, s);
        } else {
            first[0].re = std::move(a);
        }
        ++st.primes;
        st.t_learn += now() - t0;
        if (ok) { add(first); ++good; }
    };
    learn(take_prime());
    // Tiny problems (a learning run of a fraction of a millisecond, as for most systems a user
    // types): the witnesses are tested from the first prime on and the batches grow from one
    // prime on this thread, so a basis with small coefficients needs about four primes instead
    // of two parallel batches; the batches join the parallel schedule once they reach its size.
    bool tiny = st.t_learn < 3e-4;
    const int verify_threads = tiny ? 1 : threads;
    bool witnesses_ok = false;
    if (tiny) lift_re.witnesses_stable(), (void)(gaussian && lift_im.witnesses_stable());
    while (st.primes < opt.max_primes) {
        check_deadline();
        if (witnesses_ok) {
            // A full reconstruction, verified by an independent run (not a replay: an unlucky
            // learning prime would make every replay reproduce its structure).
            ++st.reconstructions;
            double t0 = now();
            std::vector<std::vector<Num>> re, im;
            bool have = lift_re.reconstruct(re, threads) && (!gaussian || lift_im.reconstruct(im, threads));
            st.t_reconstruct += now() - t0;
            if (have) {
                double tc = now();
                std::vector<QPoly> candidate(re.size());
                for (size_t k = 0; k < re.size(); ++k)
                    for (size_t j = 0; j < re[k].size(); ++j) {
                        Num c = gaussian ? Num(re[k][j].re(), im[k][j].re()) : re[k][j];
                        if (!c.is_zero()) candidate[k].push_back({layout.exps[k][j], c});
                    }
                st.t_check += now() - tc;
                uint32_t pv = take_prime(), sv = sqrt_m1(pv);
                double t1 = now();
                bool vok;
                std::vector<ModPoly> gv = run_target(pv, sv, verify_threads, true, nullptr, vok);
                st.t_verify += now() - t1;
                ++st.primes;
                ++st.full_runs;
                double tc2 = now();
                bool same = same_mod(candidate, gv, pv, sv);
                if (same && lift_re.primes() < 4) {
                    // Reconstructed from few primes: a second independent prime, so that a wrong
                    // candidate passes with probability about 2^-62 as with many primes.
                    uint32_t p2 = take_prime(), s2 = sqrt_m1(p2);
                    std::vector<ModPoly> g2 = run_target(p2, s2, verify_threads, true, nullptr, vok);
                    ++st.primes;
                    ++st.full_runs;
                    same = same_mod(candidate, g2, p2, s2);
                }
                st.t_check += now() - tc2;
                if (same) return candidate;
                Aligned dummy;
                if (!layout.align(gv, dummy) && good < 3 * (bad + 1)) {
                    // The independent run has another structure: the learning prime may have
                    // been unlucky. Learn again on a new prime.
                    ++st.relearned;
                    learn(take_prime());
                    witnesses_ok = false;
                    continue;
                }
            }
        }
        // Geometric batches (about 15% of the primes so far, a multiple of the threads).
        long want = std::max<long>(threads, (long)(0.15 * (double)st.primes));
        int batch = (int)(((want + threads - 1) / threads) * threads);
        int width = threads;
        if (tiny) {
            long small = std::max<long>(1, st.primes / 2);
            if (small < threads) batch = (int)small, width = 1;
            else tiny = false;
        }
        std::vector<uint32_t> ps(batch);
        for (auto& p : ps) p = take_prime();
        std::vector<Img> res(batch);
        std::vector<char> okv(batch, 0);
        std::atomic<int> next_k{0};
        double tb = now();
        if (width == 1)
            for (int k = 0; k < batch; ++k) okv[k] = image(ps[k], res[k], 1);
        else
            parallel_for(threads, [&](int) {
                for (int k; (k = next_k.fetch_add(1)) < batch;) okv[k] = image(ps[k], res[k], 1);
            });
        st.t_replay += now() - tb;
        st.primes += batch;
        st.full_runs += fallbacks.exchange(0);
        std::vector<Img> keep;
        for (int k = 0; k < batch; ++k) {
            if (okv[k]) { keep.push_back(std::move(res[k])); ++good; }
            else ++bad;
        }
        if (bad > good) {  // most primes disagree with the learned structure
            ++st.relearned;
            learn(take_prime());
            witnesses_ok = false;
            continue;
        }
        if (width == 1) {
            double tl = now();
            std::vector<const Aligned*> re, im;
            std::vector<uint32_t> pk;
            for (auto& g : keep) re.push_back(&g.re), im.push_back(&g.im), pk.push_back(g.p);
            lift_re.add_batch(re, pk, 1);
            if (gaussian) lift_im.add_batch(im, pk, 1);
            st.t_lift += now() - tl;
        } else {
            add(keep);
        }
        witnesses_ok = lift_re.witnesses_stable() && (!gaussian || lift_im.witnesses_stable());
    }
    throw UnsupportedDomainError("groebner: no stable reconstruction within the prime limit");
}

}  // namespace wolfsymb::gb
