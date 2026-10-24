#include "groebner/f4.hpp"
#include "groebner/f4_impl.hpp"

#include <algorithm>
#include <cstring>
#include <exception>
#include <atomic>
#include <chrono>
#include <map>
#include <mutex>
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
                             Trace* record = nullptr, const Trace* replay = nullptr, int threads = 1, uint32_t sqrt_m1 = 0) {
    F4 f(nvars, order, p, record, replay);
    f.set_threads(threads);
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

using Signature = std::vector<std::vector<uint32_t>>;

Signature signature(const std::vector<ModPoly>& g) {
    Signature s;
    for (const ModPoly& f : g) s.push_back(f[0].exp);
    return s;
}

// Chinese remaindering of the bases modulo the accepted primes.
class Lift {
public:
    void add(const std::vector<ModPoly>& g, uint32_t p) {
        if (polys_.empty()) polys_.resize(g.size());
        for (size_t k = 0; k < g.size(); ++k) {
            auto& P = polys_[k];
            std::vector<char> hit(P.vals.size(), 0);
            for (const ModTerm& t : g[k]) {
                auto it = P.index.find(t.exp);
                size_t i;
                if (it == P.index.end()) {
                    i = P.vals.size();
                    P.index.emplace(t.exp, i);
                    P.vals.emplace_back();  // zero modulo all earlier primes
                    hit.push_back(0);
                } else {
                    i = it->second;
                }
                if (primes_ == 0) fmpz_set_ui(P.vals[i].v, t.coeff);
                else fmpz_CRT_ui(P.vals[i].v, P.vals[i].v, M_.v, t.coeff, p, 0);
                hit[i] = 1;
            }
            if (primes_ > 0)
                for (size_t i = 0; i < hit.size(); ++i)
                    if (!hit[i]) fmpz_CRT_ui(P.vals[i].v, P.vals[i].v, M_.v, 0, p, 0);
        }
        if (fmpz_is_zero(M_.v)) fmpz_set_ui(M_.v, p);
        else fmpz_mul_ui(M_.v, M_.v, p);
        ++primes_;
    }

    // Rational reconstruction of every coefficient; false if one fails.
    bool reconstruct(std::vector<QPoly>& out) const {
        out.clear();
        fmpq_t q;
        fmpq_init(q);
        bool ok = true;
        for (const auto& P : polys_) {
            QPoly f;
            for (const auto& [e, i] : P.index) {
                if (fmpz_is_zero(P.vals[i].v)) continue;
                if (!fmpq_reconstruct_fmpz(q, P.vals[i].v, M_.v)) { ok = false; break; }
                f.push_back({e, Num::take_real(q)});
            }
            if (!ok) break;
            out.push_back(std::move(f));
        }
        fmpq_clear(q);
        return ok;
    }

    long primes() const { return primes_; }

private:
    struct PolyData {
        std::map<std::vector<uint32_t>, size_t> index;
        std::vector<Z> vals;
    };
    std::vector<PolyData> polys_;
    Z M_;
    long primes_ = 0;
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

// The basis modulo one prime: one embedding for real input; for Gaussian input the real
// and imaginary parts recovered from the embeddings i -> s and i -> -s.
struct Image {
    std::vector<ModPoly> re, im, plus;  // plus: the basis under i -> s (for verification)
    bool ok = true;
};

Image combine(std::vector<ModPoly> g1, const std::vector<ModPoly>& g2, uint32_t p, uint32_t s) {
    Image img;
    if (signature(g1) != signature(g2)) {
        img.ok = false;
        return img;
    }
    uint64_t inv2 = n_invmod(2, p), inv2s = n_invmod((2ull * s) % p, p);
    for (size_t k = 0; k < g1.size(); ++k) {
        std::map<std::vector<uint32_t>, std::pair<uint32_t, uint32_t>> terms;
        for (const ModTerm& t : g1[k]) terms[t.exp].first = t.coeff;
        for (const ModTerm& t : g2[k]) terms[t.exp].second = t.coeff;
        ModPoly re, im;
        for (auto& [e, c] : terms) {
            uint64_t a = ((uint64_t)c.first + c.second) % p * inv2 % p;
            uint64_t b = ((uint64_t)c.first + p - c.second) % p * inv2s % p;
            if (a) re.push_back({e, (uint32_t)a});
            if (b) im.push_back({e, (uint32_t)b});
        }
        img.re.push_back(std::move(re));
        img.im.push_back(std::move(im));
    }
    img.plus = std::move(g1);
    return img;
}

}  // namespace

std::vector<ModPoly> groebner_mod(const std::vector<QPoly>& input, int nvars, OrderSpec order, uint32_t p, F4Stats* stats) {
    if (p < 3 || p >= (1u << 31) || !n_is_prime(p)) throw UnsupportedDomainError("groebner: the modulus must be a prime below 2^31");
    return run_mod(input, nvars, order, p, stats, nullptr, nullptr, default_threads());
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
    auto sqrt_m1 = [](uint32_t p) { return gaussian_sqrt_m1(p); };

    std::map<Signature, std::vector<std::pair<uint32_t, Image>>> by_sig;
    Signature current;
    Lift lift_re, lift_im;
    std::vector<QPoly> candidate;
    bool have_candidate = false;
    long used = 0;
    CancelToken token = cancel_token();
    Trace trace;
    // The basis modulo p under i -> s, replaying the trace (a full run if the prime breaks it).
    auto run_one = [&](uint32_t p, uint32_t s) {
        try {
            return run_mod(in, nvars, order, p, nullptr, nullptr, &trace, 1, s);
        } catch (const TraceMismatch&) {
            return run_mod(in, nvars, order, p, nullptr, nullptr, nullptr, 1, s);
        }
    };
    auto image = [&](uint32_t p, std::vector<ModPoly> g1) {
        if (!gaussian) {
            Image img;
            img.re = g1;
            img.plus = std::move(g1);
            return img;
        }
        uint32_t s = sqrt_m1(p);
        return combine(std::move(g1), run_one(p, p - s), p, s);
    };
    auto keep = [&](uint32_t p, Image img) {
        if (img.ok) by_sig[signature(img.plus)].push_back({p, std::move(img)});
    };
    // Learning run on the first prime; the other primes replay its trace.
    {
        uint32_t p0 = take_prime();
        uint32_t s0 = gaussian ? sqrt_m1(p0) : 0;
        std::vector<ModPoly> g0 = run_mod(in, nvars, order, p0, nullptr, &trace, nullptr, threads, s0);
        keep(p0, image(p0, std::move(g0)));
        used = 1;
    }
    while (used < opt.max_primes) {
        check_deadline();
        int batch = threads;
        std::vector<uint32_t> ps(batch);
        for (auto& p : ps) p = take_prime();
        std::vector<Image> res(batch);
        std::vector<std::exception_ptr> err(batch);
        auto work = [&](int k) {
            try {
                WorkerScope scope(token);
                uint32_t s = gaussian ? sqrt_m1(ps[k]) : 0;
                res[k] = image(ps[k], run_one(ps[k], s));
            } catch (...) {
                err[k] = std::current_exception();
            }
        };
        if (batch == 1) {
            work(0);
        } else {
            std::vector<std::thread> pool;
            for (int k = 0; k < batch; ++k) pool.emplace_back(work, k);
            for (auto& t : pool) t.join();
        }
        for (auto& e : err)
            if (e) std::rethrow_exception(e);
        used += batch;
        for (int k = 0; k < batch; ++k) {
            if (!res[k].ok) continue;
            // A reconstruction that reproduces the basis modulo a new prime is accepted.
            uint32_t s = gaussian ? sqrt_m1(ps[k]) : 0;
            if (have_candidate && signature(res[k].plus) == current && same_mod(candidate, res[k].plus, ps[k], s))
                return candidate;
            keep(ps[k], std::move(res[k]));
        }
        if (by_sig.empty()) continue;
        // The majority leading-monomial set; unlucky primes are discarded.
        const Signature* best = nullptr;
        size_t count = 0;
        for (auto& [sg, v] : by_sig)
            if (v.size() > count) { best = &sg; count = v.size(); }
        auto& v = by_sig[*best];
        if (*best != current) {
            current = *best;
            lift_re = Lift();
            lift_im = Lift();
        }
        for (size_t k = (size_t)lift_re.primes(); k < v.size(); ++k) {
            lift_re.add(v[k].second.re, v[k].first);
            if (gaussian) lift_im.add(v[k].second.im, v[k].first);
        }
        std::vector<QPoly> re, im;
        have_candidate = lift_re.reconstruct(re) && (!gaussian || lift_im.reconstruct(im));
        if (have_candidate) {
            // Real and imaginary parts merged, in the order of the modular basis.
            candidate.clear();
            for (size_t k = 0; k < re.size(); ++k) {
                std::map<std::vector<uint32_t>, std::pair<Num, Num>> terms;
                for (auto& t : re[k]) terms[t.exp].first = t.coeff;
                if (gaussian)
                    for (auto& t : im[k]) terms[t.exp].second = t.coeff;
                QPoly f;
                for (auto& [e, c] : terms) f.push_back({e, Num(c.first.re(), c.second.re())});
                candidate.push_back(std::move(f));
            }
        }
    }
    throw UnsupportedDomainError("groebner: no stable reconstruction within the prime limit");
}

}  // namespace wolfsymb::gb
