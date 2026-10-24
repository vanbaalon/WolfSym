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
#include "core/error.hpp"

namespace wolfsymb::gb {

namespace {

using namespace detail;

uint32_t mod_rational(const fmpq* q, uint32_t p) {
    ulong n = fmpz_fdiv_ui(fmpq_numref(q), p);
    ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
    if (d == 0) throw DivisionByZeroError("groebner: a coefficient's denominator is divisible by the prime");
    return (uint32_t)n_mulmod2_preinv(n, n_invmod(d, p), p, n_preinvert_limb(p));
}

// The image of c in F_p, with i mapped to s (s^2 = -1 mod p; s = 0 for real c only).
uint32_t mod_coeff(const Num& c, uint32_t p, uint32_t s = 0) {
    uint32_t a = mod_rational(c.re(), p);
    if (c.is_real()) return a;
    if (!s) throw UnsupportedDomainError("groebner: non-real coefficient");
    uint64_t b = mod_rational(c.im(), p);
    return (uint32_t)((a + b * s) % p);
}

int default_threads() { return (int)std::min(8u, std::max(1u, std::thread::hardware_concurrency())); }

std::vector<ModPoly> run_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats,
                             Trace* record = nullptr, const Trace* replay = nullptr, int threads = 1, uint32_t sqrt_m1 = 0,
                             bool monte_carlo = false) {
    F4 f(nvars, order, p, record);
    f.set_threads(threads);
    f.set_monte_carlo(monte_carlo);
    for (const QPoly& q : input) {
        std::vector<std::pair<Mon, uint32_t>> terms;
        for (const Term& t : q) {
            uint32_t c = mod_coeff(t.coeff, p, sqrt_m1);
            if (c) terms.push_back({f.T.insert(t.exp.data()), c});
        }
        std::sort(terms.begin(), terms.end(), [&](auto& a, auto& b) { return f.T.cmp(a.first, b.first) > 0; });
        Poly g;
        for (auto& [m, c] : terms) {
            if (!g.m.empty() && g.m.back() == m) {
                g.c.back() = (uint32_t)(((uint64_t)g.c.back() + c) % p);
                if (!g.c.back()) { g.m.pop_back(); g.c.pop_back(); }
                continue;
            }
            g.m.push_back(m);
            g.c.push_back(c);
        }
        if (!g.m.empty()) f.add(std::move(g));
    }
    f.run();
    std::vector<Poly> R = f.reduced();
    if (stats) *stats = f.st;
    std::vector<ModPoly> out;
    for (const Poly& g : R) {
        ModPoly mp;
        for (size_t k = 0; k < g.m.size(); ++k) {
            const uint16_t* e = f.T.exp(g.m[k]);
            mp.push_back({std::vector<uint32_t>(e, e + nvars), g.c[k]});
        }
        out.push_back(std::move(mp));
    }
    return out;
}

// ---------------------------------------------------------------- multi-modular driver

struct Z {
    fmpz_t v;
    Z() { fmpz_init(v); }
    Z(const Z& o) { fmpz_init_set(v, o.v); }
    Z& operator=(const Z& o) { fmpz_set(v, o.v); return *this; }
    ~Z() { fmpz_clear(v); }
};


// Chinese remaindering of the bases modulo the accepted primes.
// ---------------------------------------------------------------- aligned images and lifting

// Coefficient arrays aligned with the structure learned on the first prime.
using Aligned = std::vector<std::vector<uint32_t>>;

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

// Chinese remaindering of aligned images, a batch of primes at a time: the batch residues
// are combined modulo the batch product first (small numbers, precomputed idempotents),
// then one big step per coefficient; parallel over elements.
class Lift {
public:
    void add_batch(const std::vector<const Aligned*>& imgs, const std::vector<uint32_t>& ps, int threads) {
        if (imgs.empty()) return;
        if (vals_.empty()) {
            vals_.resize(imgs[0]->size());
            for (size_t k = 0; k < vals_.size(); ++k) vals_[k].resize((*imgs[0])[k].size());
        }
        const size_t b = ps.size();
        // Batch product Pb, idempotents e_t (e_t = 1 mod p_t, 0 mod the others), and
        // inv = M^-1 mod Pb (M: the modulus so far).
        Z Pb;
        fmpz_one(Pb.v);
        for (uint32_t p : ps) fmpz_mul_ui(Pb.v, Pb.v, p);
        std::vector<Z> e(b);
        Z q, t;
        for (size_t i = 0; i < b; ++i) {
            fmpz_divexact_ui(q.v, Pb.v, ps[i]);
            ulong r = fmpz_fdiv_ui(q.v, ps[i]);
            fmpz_mul_ui(e[i].v, q.v, n_invmod(r, ps[i]));
        }
        Z inv;
        bool first = fmpz_is_zero(M_.v);
        if (!first) {
            fmpz_mod(t.v, M_.v, Pb.v);
            fmpz_invmod(inv.v, t.v, Pb.v);
        }
        const size_t nk = vals_.size();
        std::atomic<size_t> next{0};
        auto work = [&]() {
            Z r, d;
            for (size_t k; (k = next.fetch_add(1)) < nk;) {
                for (size_t j = 0; j < vals_[k].size(); ++j) {
                    fmpz_zero(r.v);
                    for (size_t i = 0; i < b; ++i) fmpz_addmul_ui(r.v, e[i].v, (*imgs[i])[k][j]);
                    fmpz_mod(r.v, r.v, Pb.v);
                    if (first) {
                        fmpz_swap(vals_[k][j].v, r.v);
                        continue;
                    }
                    // v += M ((r - v) inv mod Pb)
                    fmpz_mod(d.v, vals_[k][j].v, Pb.v);
                    fmpz_sub(d.v, r.v, d.v);
                    fmpz_mul(d.v, d.v, inv.v);
                    fmpz_mod(d.v, d.v, Pb.v);
                    fmpz_addmul(vals_[k][j].v, M_.v, d.v);
                }
            }
        };
        run_parallel(work, threads, nk);
        if (first) fmpz_set(M_.v, Pb.v);
        else fmpz_mul(M_.v, M_.v, Pb.v);
        primes_ += (long)b;
    }

    // Coefficient reconstruction. Per element, Delta is the lcm of the denominators found so
    // far; Delta c is tried as an integer first (accepted when it is 64 bits below the
    // modulus: a random residue lands there with probability 2^-64), which needs about half
    // the primes of rational reconstruction once the denominators are known.
    bool reconstruct(std::vector<std::vector<Num>>& out, int threads) const {
        out.assign(vals_.size(), {});
        std::atomic<bool> ok{true};
        std::atomic<size_t> next{0};
        auto work = [&]() {
            fmpq_t q;
            fmpz_t delta, x;
            fmpq_init(q);
            fmpz_init(delta);
            fmpz_init(x);
            for (size_t k; ok && (k = next.fetch_add(1)) < vals_.size();) {
                fmpz_one(delta);
                out[k].reserve(vals_[k].size());
                for (size_t j = 0; j < vals_[k].size(); ++j) {
                    if (fmpz_is_zero(vals_[k][j].v)) { out[k].push_back(Num(0)); continue; }
                    if (!coefficient(q, vals_[k][j].v, delta, x)) { ok = false; break; }
                    out[k].push_back(Num::take_real(q));
                }
            }
            fmpq_clear(q);
            fmpz_clear(delta);
            fmpz_clear(x);
        };
        run_parallel(work, threads, vals_.size());
        return ok;
    }

    // A few witness coefficients (the last terms of the last elements and of the first): the
    // full reconstruction is attempted only when they reconstruct and agree with the previous
    // attempt.
    bool witnesses_stable() {
        std::vector<std::string> now;
        fmpq_t q;
        fmpz_t delta, x;
        fmpq_init(q);
        fmpz_init(delta);
        fmpz_init(x);
        bool ok = true;
        std::vector<size_t> ks;
        for (size_t k = vals_.size(); k-- > 0 && ks.size() < 3;) ks.push_back(k);
        if (!vals_.empty()) ks.push_back(0);
        for (size_t k : ks) {
            if (vals_[k].empty()) continue;
            fmpz_one(delta);
            if (!coefficient(q, vals_[k].back().v, delta, x)) { ok = false; break; }
            char* str = fmpq_get_str(nullptr, 10, q);
            now.push_back(str);
            flint_free(str);
        }
        fmpq_clear(q);
        fmpz_clear(delta);
        fmpz_clear(x);
        bool stable = ok && now == witnesses_;
        witnesses_ = ok ? now : std::vector<std::string>{};
        return stable;
    }

    long primes() const { return primes_; }

private:
    template <class F>
    static void run_parallel(F& work, int threads, size_t items) {
        int nt = (int)std::min<size_t>((size_t)std::max(1, threads), std::max<size_t>(1, items / 4));
        if (nt <= 1) { work(); return; }
        CancelToken token = cancel_token();
        std::vector<std::thread> pool;
        for (int i = 0; i < nt; ++i)
            pool.emplace_back([&]() {
                WorkerScope scope(token);
                work();
            });
        for (auto& th : pool) th.join();
    }
    bool coefficient(fmpq_t q, const fmpz_t a, fmpz_t delta, fmpz_t x) const {
        fmpz_mul(x, delta, a);
        fmpz_smod(x, x, M_.v);
        if ((slong)fmpz_bits(x) + 64 < (slong)fmpz_bits(M_.v)) {
            fmpq_set_fmpz_frac(q, x, delta);
            return true;
        }
        if (!fmpq_reconstruct_fmpz(q, a, M_.v)) return false;
        fmpz_lcm(delta, delta, fmpq_denref(q));
        return true;
    }

    std::vector<std::vector<Z>> vals_;
    Z M_;
    long primes_ = 0;
    std::vector<std::string> witnesses_;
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
    CancelToken token = cancel_token();
    Trace trace;
    Layout layout;
    Lift lift_re, lift_im;
    long good = 0, bad = 0;  // images that fit the learned structure, and those that do not
    std::atomic<long> fallbacks{0};  // full runs in place of a replay (worker threads)

    // The image modulo p under i -> s, aligned: a replay, or a full run mapped onto the layout.
    auto aligned_one = [&](uint32_t p, uint32_t s, Aligned& out, int inner_threads) {
        try {
            out = replay_aligned(in, trace, p, s);
            return true;
        } catch (const TraceMismatch&) {
            ++fallbacks;
            return layout.align(run_mod(in, nvars, order, p, nullptr, nullptr, nullptr, inner_threads, s, true), out);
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
        std::vector<ModPoly> g0 = run_mod(in, nvars, order, p, nullptr, &trace, nullptr, threads, sqrt_m1(p), false);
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
    bool witnesses_ok = false;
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
                std::vector<ModPoly> gv = run_mod(in, nvars, order, pv, nullptr, nullptr, nullptr, threads, sv, true);
                st.t_verify += now() - t1;
                ++st.primes;
                ++st.full_runs;
                double tc2 = now();
                bool same = same_mod(candidate, gv, pv, sv);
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
        std::vector<uint32_t> ps(batch);
        for (auto& p : ps) p = take_prime();
        std::vector<Img> res(batch);
        std::vector<char> okv(batch, 0);
        std::vector<std::exception_ptr> err(threads);
        std::atomic<int> next_k{0};
        double tb = now();
        auto worker = [&](int w) {
            try {
                WorkerScope scope(token);
                for (int k; (k = next_k.fetch_add(1)) < batch;) okv[k] = image(ps[k], res[k], 1);
            } catch (...) {
                err[w] = std::current_exception();
            }
        };
        if (threads == 1) {
            worker(0);
        } else {
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) pool.emplace_back(worker, t);
            for (auto& t : pool) t.join();
        }
        for (auto& e : err)
            if (e) std::rethrow_exception(e);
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
        add(keep);
        witnesses_ok = lift_re.witnesses_stable() && (!gaussian || lift_im.witnesses_stable());
    }
    throw UnsupportedDomainError("groebner: no stable reconstruction within the prime limit");
}

}  // namespace wolfsymb::gb
