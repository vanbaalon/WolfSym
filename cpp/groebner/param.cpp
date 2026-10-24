#include "groebner/param.hpp"

#include <functional>
#include <map>
#include <random>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod_poly.h>

#include "expr/ops.hpp"
#include "groebner/f4_impl.hpp"
#include "poly/ratrecon.hpp"

namespace wolfsymb::gb {

namespace {

using namespace detail;

// Integer inputs: each polynomial times the lcm of its denominators; terms grouped by the
// generator exponents, each with its coefficient polynomial in t (integer coefficients).
struct ParamPoly {
    std::map<std::vector<uint32_t>, std::vector<std::pair<uint32_t, Z>>> terms;  // x-exps -> [(t-exp, c)]
};

std::vector<ParamPoly> prepare(const std::vector<QPoly>& input, int n) {
    std::vector<ParamPoly> out;
    for (const QPoly& q : input) {
        fmpz_t L;
        fmpz_init_set_ui(L, 1);
        for (const Term& t : q) {
            if (!t.coeff.is_real()) { fmpz_clear(L); throw UnsupportedDomainError("groebner: non-real coefficient"); }
            fmpz_lcm(L, L, fmpq_denref(t.coeff.re()));
        }
        ParamPoly pp;
        for (const Term& t : q) {
            if (t.coeff.is_zero()) continue;
            Z c;
            fmpz_divexact(c.v, L, fmpq_denref(t.coeff.re()));
            fmpz_mul(c.v, c.v, fmpq_numref(t.coeff.re()));
            std::vector<uint32_t> x(t.exp.begin(), t.exp.begin() + n);
            pp.terms[x].push_back({t.exp[n], c});
        }
        fmpz_clear(L);
        if (!pp.terms.empty()) out.push_back(std::move(pp));
    }
    return out;
}

// The input specialised at t = a modulo p: per polynomial, (x-exps, value) with value != 0.
std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>> specialise(const std::vector<ParamPoly>& in, uint32_t p,
                                                                                 uint32_t a) {
    std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>> out;
    for (const ParamPoly& pp : in) {
        std::vector<std::pair<std::vector<uint32_t>, uint32_t>> f;
        for (auto& [x, cs] : pp.terms) {
            uint64_t v = 0;
            for (auto& [e, c] : cs) {
                uint64_t ce = fmpz_fdiv_ui(c.v, p);
                v = (v + ce * n_powmod2_ui_preinv(a, e, p, n_preinvert_limb(p))) % p;
            }
            if (v) f.push_back({x, (uint32_t)v});
        }
        out.push_back(std::move(f));
    }
    return out;
}

struct Learned {
    Trace trace;
    bool fglm = false;  // the trace is grevlex; images are converted to lex by FGLM
    int nvars = 0;
    std::vector<std::vector<std::vector<uint32_t>>> exps;  // layout: per element, term exponents
};

std::vector<QPoly> as_qpolys(const std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>>& sp) {
    std::vector<QPoly> out;
    for (auto& f : sp) {
        QPoly q;
        for (auto& [x, v] : f) q.push_back({x, Num((long)v)});
        out.push_back(std::move(q));
    }
    return out;
}

// The basis at (p, a) as aligned arrays, by replay (throws TraceMismatch).
Aligned replay_at(const Learned& L, const std::vector<ParamPoly>& in, uint32_t p, uint32_t a) {
    auto sp = specialise(in, p, a);
    const Trace& T = L.trace;
    if (sp.size() != T.inputs.size()) throw TraceMismatch();
    std::vector<std::vector<uint32_t>> aligned(sp.size());
    for (size_t i = 0; i < sp.size(); ++i) {
        if (sp[i].size() != T.inputs[i].size()) throw TraceMismatch();
        std::map<std::vector<uint32_t>, uint32_t> byexp(sp[i].begin(), sp[i].end());
        for (const auto& e : T.inputs[i]) {
            auto it = byexp.find(e);
            if (it == byexp.end()) throw TraceMismatch();
            aligned[i].push_back(it->second);
        }
    }
    Replayer R(T, p);
    auto res = R.run(std::move(aligned));
    Aligned out(res.size());
    for (size_t k = 0; k < res.size(); ++k) {
        const auto& sup = T.final_supports[k];
        out[k].assign(sup.size(), 0);
        size_t j = 0;
        for (auto& [c, v] : res[k]) {
            while (j < sup.size() && sup[j] < c) ++j;
            if (j == sup.size()) throw TraceMismatch();
            out[k][j] = v;
        }
    }
    if (L.fglm) {
        std::vector<ModPoly> lex;
        if (!fglm_replayed(T, out, L.nvars, p, lex) ||
            !align_exps(L.exps, lex, out))
            throw TraceMismatch();
    }
    return out;
}

// Per prime: every coefficient as (numerator, monic denominator) mod p, from values at points.
struct PrimeImage {
    bool ok = false;
    std::vector<std::vector<std::pair<std::vector<ulong>, std::vector<ulong>>>> rf;  // [element][term]
};

PrimeImage reconstruct_prime(const Learned& L, const std::vector<ParamPoly>& in, uint32_t p, uint64_t seed, size_t max_points) {
    PrimeImage img;
    std::mt19937_64 rng(seed ^ p);
    std::vector<ulong> xs;
    std::vector<Aligned> vals;
    auto add_point = [&]() {
        for (int tries = 0; tries < 20; ++tries) {
            uint32_t a = (uint32_t)(rng() % (p - 1)) + 1;
            if (std::find(xs.begin(), xs.end(), (ulong)a) != xs.end()) continue;
            try {
                vals.push_back(replay_at(L, in, p, a));
                xs.push_back(a);
                return true;
            } catch (const TraceMismatch&) {
                continue;  // a bad value of t (a coefficient or a pivot vanishes): another one
            }
        }
        return false;
    };
    size_t N = 8;
    while (N <= max_points) {
        while (xs.size() < N + 2)
            if (!add_point()) return img;
        img.rf.assign(L.exps.size(), {});
        bool all = true;
        nmod_poly_t num, den;
        nmod_poly_init(num, p);
        nmod_poly_init(den, p);
        std::vector<ulong> X(xs.begin(), xs.begin() + N), Y(N);
        for (size_t k = 0; k < L.exps.size() && all; ++k) {
            img.rf[k].resize(L.exps[k].size());
            for (size_t j = 0; j < L.exps[k].size() && all; ++j) {
                for (size_t q = 0; q < N; ++q) Y[q] = vals[q][k][j];
                if (!rational_reconstruct(num, den, X, Y, p)) { all = false; break; }
                for (size_t z = N; z < N + 2 && all; ++z) {  // the extra points
                    ulong dv = nmod_poly_evaluate_nmod(den, xs[z]);
                    if (dv == 0) { all = false; break; }
                    ulong v = n_mulmod2_preinv(nmod_poly_evaluate_nmod(num, xs[z]), n_invmod(dv, p), p, n_preinvert_limb(p));
                    if (v != vals[z][k][j]) all = false;
                }
                if (!all) break;
                auto& [a, b] = img.rf[k][j];
                for (slong d = 0; d <= nmod_poly_degree(num); ++d) a.push_back(nmod_poly_get_coeff_ui(num, d));
                for (slong d = 0; d <= nmod_poly_degree(den); ++d) b.push_back(nmod_poly_get_coeff_ui(den, d));
            }
        }
        nmod_poly_clear(num);
        nmod_poly_clear(den);
        if (all) {
            img.ok = true;
            return img;
        }
        N *= 2;
    }
    return img;
}

// The degree layout of an image: (deg num + 1, deg den + 1) per coefficient.
std::vector<std::pair<size_t, size_t>> degrees(const PrimeImage& im) {
    std::vector<std::pair<size_t, size_t>> d;
    for (auto& el : im.rf)
        for (auto& [a, b] : el) d.push_back({a.size(), b.size()});
    return d;
}

Aligned flatten(const PrimeImage& im) {
    Aligned out;
    for (auto& el : im.rf)
        for (auto& [a, b] : el) {
            std::vector<uint32_t> v;
            for (ulong c : a) v.push_back((uint32_t)c);
            for (ulong c : b) v.push_back((uint32_t)c);
            out.push_back(std::move(v));
        }
    return out;
}

}  // namespace

std::optional<std::vector<PPoly>> groebner_one_parameter(const std::vector<QPoly>& input, int n, OrderSpec order) {
    std::vector<ParamPoly> in = prepare(input, n);
    if (in.empty()) return std::vector<PPoly>{};
    const int threads = pool_width();
    std::mt19937_64 rng(0x7a11ed);
    ulong next = (1ul << 31) - 1;
    auto take_prime = [&]() {
        ulong pp = next;
        do next -= 2; while (!n_is_prime(next));
        return (uint32_t)pp;
    };
    // Learning run at a random point.
    Learned L;
    for (int attempt = 0;; ++attempt) {
        if (attempt == 5) return std::nullopt;
        uint32_t p0 = take_prime(), a0 = (uint32_t)(rng() % (p0 - 1)) + 1;
        auto sp = specialise(in, p0, a0);
        bool empty = false;
        for (auto& f : sp) empty = empty || f.empty();
        if (empty) continue;
        L.trace = Trace();
        L.fglm = lex_via_fglm(order, n);
        L.nvars = n;
        std::vector<ModPoly> g0 = run_mod_target(as_qpolys(sp), n, order, p0, &L.trace, threads, 0, false, L.fglm);
        L.exps.clear();
        for (auto& f : g0) {
            L.exps.emplace_back();
            for (auto& t : f) L.exps.back().push_back(t.exp);
        }
        break;
    }
    // Primes in parallel batches; the degree layout of the first good prime is kept.
    const size_t max_points = 1024;
    Lift lift;
    std::vector<std::pair<size_t, size_t>> layout;
    long good = 0, bad = 0, used = 0;
    bool witnesses_ok = false;
    for (int round = 0; round < 10000; ++round) {
        check_deadline();
        if (witnesses_ok) {
            std::vector<std::vector<Num>> cand;
            if (lift.reconstruct(cand, threads)) {
                // Check at a fresh prime and point with an independent run.
                uint32_t pv = take_prime(), av = (uint32_t)(rng() % (pv - 1)) + 1;
                auto sp = specialise(in, pv, av);
                bool vf = L.fglm;
                std::vector<ModPoly> gv = run_mod_target(as_qpolys(sp), n, order, pv, nullptr, threads, 0, false, vf);
                bool same = gv.size() == L.exps.size();
                size_t pos = 0;
                for (size_t k = 0; k < L.exps.size() && same; ++k) {
                    std::map<std::vector<uint32_t>, uint32_t> got;
                    for (auto& t : gv[k]) got[t.exp] = t.coeff;
                    for (size_t j = 0; j < L.exps[k].size() && same; ++j, ++pos) {
                        auto [dn, dd] = layout[pos];
                        auto eval = [&](size_t off, size_t len, bool& ok) {
                            uint64_t v = 0, pw = 1;
                            for (size_t d = 0; d < len; ++d) {
                                fmpz_t num, den;
                                fmpz_init(num);
                                fmpz_init(den);
                                ulong dd2 = fmpz_fdiv_ui(fmpq_denref(cand[pos][off + d].re()), pv);
                                if (dd2 == 0) ok = false;
                                ulong c = ok ? n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(cand[pos][off + d].re()), pv),
                                                                n_invmod(dd2, pv), pv, n_preinvert_limb(pv))
                                             : 0;
                                fmpz_clear(num);
                                fmpz_clear(den);
                                v = (v + c * pw) % pv;
                                pw = pw * av % pv;
                            }
                            return v;
                        };
                        bool ok = true;
                        uint64_t nv = eval(0, dn, ok), dv = eval(dn, dd, ok);
                        if (!ok || dv == 0) { same = false; break; }
                        uint64_t v = nv * n_invmod(dv, pv) % pv;
                        auto it = got.find(L.exps[k][j]);
                        uint64_t w = it == got.end() ? 0 : it->second;
                        if (v != w) same = false;
                        if (it != got.end()) got.erase(it);
                    }
                    if (!got.empty()) same = false;
                }
                if (same) {
                    std::vector<PPoly> out(L.exps.size());
                    size_t p2 = 0;
                    for (size_t k = 0; k < L.exps.size(); ++k)
                        for (size_t j = 0; j < L.exps[k].size(); ++j, ++p2) {
                            auto [dn, dd] = layout[p2];
                            RatFun rf;
                            rf.num.assign(cand[p2].begin(), cand[p2].begin() + dn);
                            rf.den.assign(cand[p2].begin() + dn, cand[p2].begin() + dn + dd);
                            if (dn == 0) continue;  // a zero coefficient
                            out[k].push_back({L.exps[k][j], std::move(rf)});
                        }
                    return out;
                }
            }
        }
        int batch = round == 0 ? 1 : (int)std::max<long>(threads, ((long)(0.15 * (double)used) + threads - 1) / threads * threads);
        std::vector<uint32_t> ps(batch);
        for (auto& pp : ps) pp = take_prime();
        std::vector<PrimeImage> res(batch);
        std::atomic<int> next_k{0};
        parallel_for(std::min(threads, batch), [&](int) {
            for (int k; (k = next_k.fetch_add(1)) < batch;) res[k] = reconstruct_prime(L, in, ps[k], 0xabcdef + (uint64_t)k, max_points);
        });
        used += batch;
        std::vector<Aligned> imgs;
        std::vector<uint32_t> ips;
        for (int k = 0; k < batch; ++k) {
            if (!res[k].ok) { ++bad; continue; }
            auto d = degrees(res[k]);
            if (layout.empty()) layout = d;
            if (d != layout) { ++bad; continue; }
            imgs.push_back(flatten(res[k]));
            ips.push_back(ps[k]);
            ++good;
        }
        if (good == 0 && bad >= 4) return std::nullopt;  // degrees beyond the point budget, or no stable layout
        if (bad > 2 * good + 8) return std::nullopt;
        if (imgs.empty()) continue;
        std::vector<const Aligned*> ptrs;
        for (auto& v : imgs) ptrs.push_back(&v);
        lift.add_batch(ptrs, ips, threads);
        witnesses_ok = lift.witnesses_stable();
    }
    return std::nullopt;
}


// ---------------------------------------------------------------- several parameters

namespace {

// Inputs with k parameters: per polynomial, x-exps -> [(parameter exponents, integer coefficient)].
struct MParamPoly {
    std::map<std::vector<uint32_t>, std::vector<std::pair<std::vector<uint32_t>, Z>>> terms;
};

std::vector<MParamPoly> prepare_k(const std::vector<QPoly>& input, int n, int k) {
    std::vector<MParamPoly> out;
    for (const QPoly& q : input) {
        fmpz_t L;
        fmpz_init_set_ui(L, 1);
        for (const Term& t : q) {
            if (!t.coeff.is_real()) { fmpz_clear(L); throw UnsupportedDomainError("groebner: non-real coefficient"); }
            fmpz_lcm(L, L, fmpq_denref(t.coeff.re()));
        }
        MParamPoly pp;
        for (const Term& t : q) {
            if (t.coeff.is_zero()) continue;
            Z c;
            fmpz_divexact(c.v, L, fmpq_denref(t.coeff.re()));
            fmpz_mul(c.v, c.v, fmpq_numref(t.coeff.re()));
            std::vector<uint32_t> x(t.exp.begin(), t.exp.begin() + n), e(t.exp.begin() + n, t.exp.begin() + n + k);
            pp.terms[x].push_back({e, c});
        }
        fmpz_clear(L);
        if (!pp.terms.empty()) out.push_back(std::move(pp));
    }
    return out;
}

std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>> specialise_k(const std::vector<MParamPoly>& in, uint32_t p,
                                                                                   const std::vector<uint32_t>& a) {
    ulong pinv = n_preinvert_limb(p);
    std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>> out;
    for (const MParamPoly& pp : in) {
        std::vector<std::pair<std::vector<uint32_t>, uint32_t>> f;
        for (auto& [x, cs] : pp.terms) {
            uint64_t v = 0;
            for (auto& [e, c] : cs) {
                uint64_t term = fmpz_fdiv_ui(c.v, p);
                for (size_t j = 0; j < e.size(); ++j)
                    if (e[j]) term = n_mulmod2_preinv(term, n_powmod2_ui_preinv(a[j], e[j], p, pinv), p, pinv);
                v = (v + term) % p;
            }
            if (v) f.push_back({x, (uint32_t)v});
        }
        out.push_back(std::move(f));
    }
    return out;
}

Aligned replay_at_k(const Learned& L, const std::vector<MParamPoly>& in, uint32_t p, const std::vector<uint32_t>& a) {
    auto sp = specialise_k(in, p, a);
    const Trace& T = L.trace;
    if (sp.size() != T.inputs.size()) throw TraceMismatch();
    std::vector<std::vector<uint32_t>> aligned(sp.size());
    for (size_t i = 0; i < sp.size(); ++i) {
        if (sp[i].size() != T.inputs[i].size()) throw TraceMismatch();
        std::map<std::vector<uint32_t>, uint32_t> byexp(sp[i].begin(), sp[i].end());
        for (const auto& e : T.inputs[i]) {
            auto it = byexp.find(e);
            if (it == byexp.end()) throw TraceMismatch();
            aligned[i].push_back(it->second);
        }
    }
    Replayer R(T, p);
    auto res = R.run(std::move(aligned));
    Aligned out(res.size());
    for (size_t kk = 0; kk < res.size(); ++kk) {
        const auto& sup = T.final_supports[kk];
        out[kk].assign(sup.size(), 0);
        size_t j = 0;
        for (auto& [c, v] : res[kk]) {
            while (j < sup.size() && sup[j] < c) ++j;
            if (j == sup.size()) throw TraceMismatch();
            out[kk][j] = v;
        }
    }
    if (L.fglm) {
        std::vector<ModPoly> lex;
        if (!fglm_replayed(T, out, L.nvars, p, lex) ||
            !align_exps(L.exps, lex, out))
            throw TraceMismatch();
    }
    return out;
}

// A nested rational function: a leaf value, or num/den coefficient lists (in the parameter of
// this depth, low to high; den monic) whose entries are nested functions of the next ones.
struct Nest {
    bool leaf = true;
    ulong v = 0;
    std::vector<Nest> num, den;
};
using Values = std::vector<std::vector<Nest>>;  // [element][term]

void shape(const Nest& n, std::vector<size_t>& out) {
    if (n.leaf) { out.push_back(0); return; }
    out.push_back(n.num.size() + 1);
    out.push_back(n.den.size());
    for (auto& c : n.num) shape(c, out);
    for (auto& c : n.den) shape(c, out);
}
std::vector<size_t> shape(const Values& v) {
    std::vector<size_t> out;
    for (auto& el : v)
        for (auto& n : el) shape(n, out);
    return out;
}
void flatten(const Nest& n, std::vector<uint32_t>& out) {
    if (n.leaf) { out.push_back((uint32_t)n.v); return; }
    for (auto& c : n.num) flatten(c, out);
    for (auto& c : n.den) flatten(c, out);
}

// Replaces every leaf of the trees subs[0..] (the same shape, one per value xs[i] of the
// parameter) by its rational function of that parameter; N points reconstruct, 2 check.
bool combine(const std::vector<const Nest*>& subs, const std::vector<ulong>& xs, size_t N, ulong p, Nest& out) {
    const Nest& s0 = *subs[0];
    if (s0.leaf) {
        std::vector<ulong> X(xs.begin(), xs.begin() + N), Y(N);
        for (size_t q = 0; q < N; ++q) Y[q] = subs[q]->v;
        nmod_poly_t num, den;
        nmod_poly_init(num, p);
        nmod_poly_init(den, p);
        bool ok = rational_reconstruct(num, den, X, Y, p);
        for (size_t z = N; ok && z < N + 2; ++z) {
            ulong dv = nmod_poly_evaluate_nmod(den, xs[z]);
            if (dv == 0) { ok = false; break; }
            ulong v = n_mulmod2_preinv(nmod_poly_evaluate_nmod(num, xs[z]), n_invmod(dv, p), p, n_preinvert_limb(p));
            if (v != subs[z]->v) ok = false;
        }
        if (ok) {
            out.leaf = false;
            out.num.clear();
            out.den.clear();
            for (slong d = 0; d <= nmod_poly_degree(num); ++d) out.num.push_back(Nest{true, nmod_poly_get_coeff_ui(num, d), {}, {}});
            for (slong d = 0; d <= nmod_poly_degree(den); ++d) out.den.push_back(Nest{true, nmod_poly_get_coeff_ui(den, d), {}, {}});
        }
        nmod_poly_clear(num);
        nmod_poly_clear(den);
        return ok;
    }
    out.leaf = false;
    out.num.assign(s0.num.size(), Nest{});
    out.den.assign(s0.den.size(), Nest{});
    std::vector<const Nest*> ch(subs.size());
    for (size_t i = 0; i < s0.num.size(); ++i) {
        for (size_t q = 0; q < subs.size(); ++q) ch[q] = &subs[q]->num[i];
        if (!combine(ch, xs, N, p, out.num[i])) return false;
    }
    for (size_t i = 0; i < s0.den.size(); ++i) {
        for (size_t q = 0; q < subs.size(); ++q) ch[q] = &subs[q]->den[i];
        if (!combine(ch, xs, N, p, out.den[i])) return false;
    }
    return true;
}

// The basis modulo p as nested rational functions of t_0..t_{m-1}, the other parameters fixed
// in `point`.
std::optional<Values> rec(const Learned& L, const std::vector<MParamPoly>& in, uint32_t p, int m, std::vector<uint32_t>& point,
                          std::mt19937_64& rng, size_t max_points, std::vector<size_t>& hint) {
    if (m == 0) {
        try {
            Aligned a = replay_at_k(L, in, p, point);
            Values v(a.size());
            for (size_t kk = 0; kk < a.size(); ++kk)
                for (uint32_t c : a[kk]) v[kk].push_back(Nest{true, c, {}, {}});
            return v;
        } catch (const TraceMismatch&) {
            return std::nullopt;
        }
    }
    std::vector<ulong> xs;
    std::vector<Values> subs;
    std::vector<size_t> sh;
    size_t failures = 0;
    // The point count that worked at this level before (other values of the outer parameters
    // need about as many), else 8, doubled on failure.
    for (size_t N = hint[m] ? hint[m] : 8; N <= max_points; N = N * 2) {
        while (xs.size() < N + 2) {
            check_deadline();
            if (failures > 3 * N + 20) return std::nullopt;
            uint32_t b = (uint32_t)(rng() % (p - 1)) + 1;
            if (std::find(xs.begin(), xs.end(), (ulong)b) != xs.end()) continue;
            point[m - 1] = b;
            auto sub = rec(L, in, p, m - 1, point, rng, max_points, hint);
            if (!sub) { ++failures; continue; }
            auto s2 = shape(*sub);
            if (subs.empty()) sh = s2;
            else if (s2 != sh) { ++failures; continue; }  // a special value of the parameter
            subs.push_back(std::move(*sub));
            xs.push_back(b);
        }
        Values out(subs[0].size());
        bool ok = true;
        std::vector<const Nest*> ptrs(N + 2);
        for (size_t kk = 0; kk < out.size() && ok; ++kk) {
            out[kk].resize(subs[0][kk].size());
            for (size_t j = 0; j < out[kk].size() && ok; ++j) {
                for (size_t q = 0; q < N + 2; ++q) ptrs[q] = &subs[q][kk][j];
                ok = combine(ptrs, xs, N, p, out[kk][j]);
            }
        }
        if (ok) {
            hint[m] = N;
            return out;
        }
    }
    return std::nullopt;
}

// Value of a nested function at the point (depth j: parameter t_j) modulo p; false if a
// denominator vanishes.
bool eval_nest(const Nest& n, size_t depth, const std::vector<std::vector<Num>>* unused, const std::vector<uint32_t>& a, uint32_t p,
               uint64_t& out) {
    (void)unused;
    if (n.leaf) { out = n.v; return true; }
    uint64_t nv = 0, dv = 0, pw = 1;
    for (auto& c : n.num) {
        uint64_t cv;
        if (!eval_nest(c, depth + 1, nullptr, a, p, cv)) return false;
        nv = (nv + cv * pw) % p;
        pw = pw * a[depth] % p;
    }
    pw = 1;
    for (auto& c : n.den) {
        uint64_t cv;
        if (!eval_nest(c, depth + 1, nullptr, a, p, cv)) return false;
        dv = (dv + cv * pw) % p;
        pw = pw * a[depth] % p;
    }
    if (dv == 0) return false;
    out = nv * n_invmod(dv, p) % p;
    return true;
}

// Leaves (DFS order) replaced by reconstructed rationals: the expression at depth j.
Expr nest_expr(const Nest& n, size_t depth, const std::vector<Num>& leaves, size_t& pos, const std::vector<Expr>& params,
               Context* ctx) {
    if (n.leaf) return number(ctx, leaves[pos++]);
    std::vector<Expr> num, den;
    for (size_t d = 0; d < n.num.size(); ++d) num.push_back(mul(nest_expr(n.num[d], depth + 1, leaves, pos, params, ctx), pow_si(params[depth], (long)d)));
    for (size_t d = 0; d < n.den.size(); ++d) den.push_back(mul(nest_expr(n.den[d], depth + 1, leaves, pos, params, ctx), pow_si(params[depth], (long)d)));
    if (num.empty()) return ctx->zero();
    return mul(add(ctx, num), pow(add(ctx, den), ctx->minus_one()));
}

}  // namespace

std::optional<std::vector<Expr>> groebner_parameters(const std::vector<QPoly>& input, int n, int k, OrderSpec order,
                                                     const std::vector<Expr>& gens, const std::vector<Expr>& params) {
    if (k < 1 || (int)params.size() != k || (int)gens.size() != n) throw UnsupportedDomainError("groebner_parameters: bad arguments");
    Context* ctx = gens[0].ctx();
    std::vector<MParamPoly> in = prepare_k(input, n, k);
    if (in.empty()) return std::vector<Expr>{};
    const int threads = pool_width();
    std::mt19937_64 rng(0x7a11ed + (uint64_t)k);
    ulong next = (1ul << 31) - 1;
    auto take_prime = [&]() {
        ulong pp = next;
        do next -= 2; while (!n_is_prime(next));
        return (uint32_t)pp;
    };
    auto random_point = [&](uint32_t p) {
        std::vector<uint32_t> a(k);
        for (auto& x : a) x = (uint32_t)(rng() % (p - 1)) + 1;
        return a;
    };
    Learned L;
    for (int attempt = 0;; ++attempt) {
        if (attempt == 5) return std::nullopt;
        uint32_t p0 = take_prime();
        auto sp = specialise_k(in, p0, random_point(p0));
        bool empty = false;
        for (auto& f : sp) empty = empty || f.empty();
        if (empty) continue;
        L.trace = Trace();
        L.fglm = lex_via_fglm(order, n);
        L.nvars = n;
        std::vector<ModPoly> g0 = run_mod_target(as_qpolys(sp), n, order, p0, &L.trace, threads, 0, false, L.fglm);
        L.exps.clear();
        for (auto& f : g0) {
            L.exps.emplace_back();
            for (auto& t : f) L.exps.back().push_back(t.exp);
        }
        break;
    }
    const size_t max_points = k == 1 ? 1024 : k == 2 ? 512 : 64;
    Lift lift;
    std::vector<size_t> layout;
    Values shape_proto;  // a per-prime result with the accepted shape (for rebuilding expressions)
    long good = 0, bad = 0, used = 0;
    bool witnesses_ok = false;
    for (int round = 0; round < 10000; ++round) {
        check_deadline();
        if (witnesses_ok) {
            std::vector<std::vector<Num>> cand;
            if (lift.reconstruct(cand, threads)) {
                // Leaves per position; check at a fresh prime and point by an independent run.
                uint32_t pv = take_prime();
                auto av = random_point(pv);
                auto sp = specialise_k(in, pv, av);
                bool vf = L.fglm;
                std::vector<ModPoly> gv = run_mod_target(as_qpolys(sp), n, order, pv, nullptr, threads, 0, false, vf);
                bool same = gv.size() == L.exps.size();
                size_t pos = 0;
                for (size_t kk = 0; kk < L.exps.size() && same; ++kk) {
                    std::map<std::vector<uint32_t>, uint32_t> got;
                    for (auto& t : gv[kk]) got[t.exp] = t.coeff;
                    for (size_t j = 0; j < L.exps[kk].size() && same; ++j, ++pos) {
                        // the candidate's leaves reduced mod pv, evaluated through the shape
                        Nest tree = shape_proto[kk][j];
                        size_t li = 0;
                        bool okv = true;
                        std::function<void(Nest&)> fill = [&](Nest& nd) {
                            if (nd.leaf) {
                                const Num& c = cand[pos][li++];
                                ulong d = fmpz_fdiv_ui(fmpq_denref(c.re()), pv);
                                if (d == 0) { okv = false; return; }
                                nd.v = n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(c.re()), pv), n_invmod(d, pv), pv, n_preinvert_limb(pv));
                                return;
                            }
                            for (auto& c : nd.num) fill(c);
                            for (auto& c : nd.den) fill(c);
                        };
                        fill(tree);
                        uint64_t v = 0;
                        if (!okv || !eval_nest(tree, 0, nullptr, av, pv, v)) { same = false; break; }
                        auto it = got.find(L.exps[kk][j]);
                        uint64_t w = it == got.end() ? 0 : it->second;
                        if (v != w) same = false;
                        if (it != got.end()) got.erase(it);
                    }
                    if (!got.empty()) same = false;
                }
                if (same) {
                    std::vector<Expr> out;
                    size_t p2 = 0;
                    for (size_t kk = 0; kk < L.exps.size(); ++kk) {
                        std::vector<Expr> terms;
                        for (size_t j = 0; j < L.exps[kk].size(); ++j, ++p2) {
                            size_t li = 0;
                            Expr c = nest_expr(shape_proto[kk][j], 0, cand[p2], li, params, ctx);
                            std::vector<Expr> fs{c};
                            for (int i = 0; i < n; ++i)
                                if (L.exps[kk][j][i]) fs.push_back(pow_si(gens[i], (long)L.exps[kk][j][i]));
                            terms.push_back(mul(ctx, fs));
                        }
                        out.push_back(add(ctx, terms));
                    }
                    return out;
                }
            }
        }
        int batch = round == 0 ? 1 : (int)std::max<long>(threads, ((long)(0.15 * (double)used) + threads - 1) / threads * threads);
        std::vector<uint32_t> ps(batch);
        for (auto& pp : ps) pp = take_prime();
        std::vector<std::optional<Values>> res(batch);
        std::atomic<int> next_k{0};
        parallel_for(std::min(threads, batch), [&](int) {
            for (int q; (q = next_k.fetch_add(1)) < batch;) {
                std::mt19937_64 r2(0xabcdef ^ ps[q]);
                std::vector<uint32_t> point(k, 0);
                std::vector<size_t> hint(k + 1, 0);
                res[q] = rec(L, in, ps[q], k, point, r2, max_points, hint);
            }
        });
        used += batch;
        std::vector<Aligned> imgs;
        std::vector<uint32_t> ips;
        for (int q = 0; q < batch; ++q) {
            if (!res[q]) { ++bad; continue; }
            auto sh = shape(*res[q]);
            if (layout.empty()) { layout = sh; shape_proto = *res[q]; }
            if (sh != layout) { ++bad; continue; }
            Aligned v;
            for (auto& el : *res[q])
                for (auto& nd : el) {
                    std::vector<uint32_t> leaves;
                    flatten(nd, leaves);
                    v.push_back(std::move(leaves));
                }
            imgs.push_back(std::move(v));
            ips.push_back(ps[q]);
            ++good;
        }
        if (good == 0 && bad >= 4) return std::nullopt;
        if (bad > 2 * good + 8) return std::nullopt;
        if (imgs.empty()) continue;
        std::vector<const Aligned*> ptrs;
        for (auto& v : imgs) ptrs.push_back(&v);
        lift.add_batch(ptrs, ips, threads);
        witnesses_ok = lift.witnesses_stable();
    }
    return std::nullopt;
}

}  // namespace wolfsymb::gb
