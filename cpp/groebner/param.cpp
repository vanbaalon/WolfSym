#include "groebner/param.hpp"

#include <functional>
#include <map>
#include <random>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_mpoly.h>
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
    if (L.fglm || T.homogenized) {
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
    if (L.fglm || T.homogenized) {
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
// parameter) by its rational function of that parameter; the N points of `pts` reconstruct,
// the rest check. Leaves of one tree usually share their denominator: the last one found
// (`last`, with its values at the points in `lastv`) is tried first, as a polynomial
// interpolation of y * den.
struct LastDen {
    nmod_poly_t d;
    std::vector<ulong> v;  // d at every point (reconstruction and check points)
    bool have = false;
    explicit LastDen(ulong p) { nmod_poly_init(d, p); }
    ~LastDen() { nmod_poly_clear(d); }
};

bool combine(const std::vector<const Nest*>& subs, const std::vector<ulong>& xs, const InterpPoints& pts, ulong p, Nest& out,
             LastDen& last) {
    const Nest& s0 = *subs[0];
    const size_t N = (size_t)pts.size();
    if (s0.leaf) {
        nmod_poly_t num, den;
        nmod_poly_init(num, p);
        nmod_poly_init(den, p);
        ulong pinv = n_preinvert_limb(p);
        bool ok = false;
        if (last.have) {
            std::vector<ulong> Y(N);
            for (size_t q = 0; q < N; ++q) Y[q] = n_mulmod2_preinv(subs[q]->v, last.v[q], p, pinv);
            pts.interpolate(num, Y.data());
            ok = true;
            for (size_t z = N; ok && z < xs.size(); ++z)
                ok = nmod_poly_evaluate_nmod(num, xs[z]) == n_mulmod2_preinv(subs[z]->v, last.v[z], p, pinv);
            if (ok) {
                nmod_poly_set(den, last.d);
                if (nmod_poly_degree(den) > 0) {
                    nmod_poly_t g;
                    nmod_poly_init(g, p);
                    nmod_poly_gcd(g, num, den);
                    if (nmod_poly_degree(g) > 0) {
                        nmod_poly_div(num, num, g);
                        nmod_poly_div(den, den, g);
                        ulong inv = n_invmod(nmod_poly_lead(den)[0], p);
                        nmod_poly_scalar_mul_nmod(num, num, inv);
                        nmod_poly_scalar_mul_nmod(den, den, inv);
                    }
                    nmod_poly_clear(g);
                }
            }
        }
        if (!ok) {
            std::vector<ulong> Y(N);
            for (size_t q = 0; q < N; ++q) Y[q] = subs[q]->v;
            ok = rational_reconstruct(num, den, pts, Y.data());
            for (size_t z = N; ok && z < xs.size(); ++z) {
                ulong dv = nmod_poly_evaluate_nmod(den, xs[z]);
                if (dv == 0) { ok = false; break; }
                ulong v = n_mulmod2_preinv(nmod_poly_evaluate_nmod(num, xs[z]), n_invmod(dv, p), p, pinv);
                if (v != subs[z]->v) ok = false;
            }
            if (ok && (!last.have || !nmod_poly_equal(den, last.d))) {
                nmod_poly_set(last.d, den);
                last.v.resize(xs.size());
                for (size_t q = 0; q < xs.size(); ++q) last.v[q] = nmod_poly_evaluate_nmod(den, xs[q]);
                last.have = true;
            }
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
        if (!combine(ch, xs, pts, p, out.num[i], last)) return false;
    }
    for (size_t i = 0; i < s0.den.size(); ++i) {
        for (size_t q = 0; q < subs.size(); ++q) ch[q] = &subs[q]->den[i];
        if (!combine(ch, xs, pts, p, out.den[i], last)) return false;
    }
    return true;
}

// Points needed per level: the root of a nested function reconstructs t_0 (level 1 of rec),
// its coefficients t_1 (level 2), and so on; at each level the most unknowns of a
// reconstruction, deg num + deg den + 1, over the nodes of that depth.
void level_needs(const Nest& n, int level, int k, std::vector<size_t>& need) {
    if (n.leaf || level > k) return;
    size_t u = n.num.size() + (n.den.empty() ? 0 : n.den.size() - 1);  // (dn + 1) + dd
    need[level] = std::max(need[level], u);
    for (auto& c : n.num) level_needs(c, level + 1, k, need);
    for (auto& c : n.den) level_needs(c, level + 1, k, need);
}

// The basis modulo p as nested rational functions of t_0..t_{m-1}, the other parameters fixed
// in `point`. hint[m]: points known to suffice at this level (exact after the first prime: one
// check point then; else doubling from 8 with two). The values of t_{m-1} are evaluated on up
// to `threads` threads.
std::optional<Values> rec(const Learned& L, const std::vector<MParamPoly>& in, uint32_t p, int m, std::vector<uint32_t>& point,
                          std::mt19937_64& rng, size_t max_points, std::vector<size_t>& hint, bool exact, int threads) {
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
    size_t checks = exact && hint[m] ? 1 : 2;
    for (size_t N = hint[m] ? hint[m] : 8; N <= max_points; N = std::max<size_t>(N * 2, 8), checks = 2) {
        while (xs.size() < N + checks) {
            check_deadline();
            if (failures > 3 * N + 20) return std::nullopt;
            // A batch of fresh values of t_{m-1}, evaluated in parallel.
            size_t want = N + checks - xs.size();
            std::vector<uint32_t> bs;
            while (bs.size() < want) {
                uint32_t b = (uint32_t)(rng() % (p - 1)) + 1;
                if (std::find(xs.begin(), xs.end(), (ulong)b) == xs.end() && std::find(bs.begin(), bs.end(), b) == bs.end())
                    bs.push_back(b);
            }
            std::vector<std::optional<Values>> got(bs.size());
            std::vector<std::vector<size_t>> hints(bs.size(), hint);
            auto one = [&](size_t q) {
                std::vector<uint32_t> pt = point;
                pt[m - 1] = bs[q];
                std::mt19937_64 r2(rng() ^ ((uint64_t)bs[q] << 20));
                got[q] = rec(L, in, p, m - 1, pt, r2, max_points, hints[q], exact, 1);
            };
            if (threads > 1 && bs.size() > 1) {
                std::vector<uint64_t> seeds(bs.size());
                for (auto& sd : seeds) sd = rng();
                std::atomic<size_t> next{0};
                parallel_for(std::min<int>(threads, (int)bs.size()), [&](int) {
                    for (size_t q; (q = next.fetch_add(1)) < bs.size();) {
                        std::vector<uint32_t> pt = point;
                        pt[m - 1] = bs[q];
                        std::mt19937_64 r2(seeds[q]);
                        got[q] = rec(L, in, p, m - 1, pt, r2, max_points, hints[q], exact, 1);
                    }
                });
            } else {
                for (size_t q = 0; q < bs.size(); ++q) one(q);
            }
            for (size_t q = 0; q < bs.size(); ++q) {
                if (!got[q]) { ++failures; continue; }
                auto s2 = shape(*got[q]);
                if (subs.empty()) sh = s2;
                else if (s2 != sh) { ++failures; continue; }  // a special value of the parameter
                subs.push_back(std::move(*got[q]));
                xs.push_back(bs[q]);
                for (int l = 0; l < m; ++l) hint[l] = std::max(hint[l], hints[q][l]);
            }
        }
        // Every (element, term) reconstructs independently: in parallel on the first prime.
        Values out(subs[0].size());
        std::vector<std::pair<size_t, size_t>> tasks;
        for (size_t kk = 0; kk < out.size(); ++kk) {
            out[kk].resize(subs[0][kk].size());
            for (size_t j = 0; j < out[kk].size(); ++j) tasks.push_back({kk, j});
        }
        std::atomic<bool> all_ok{true};
        std::atomic<size_t> next{0};
        InterpPoints pts(xs.data(), (slong)N, p);
        auto work = [&](int) {
            std::vector<const Nest*> ptrs(xs.size());
            LastDen last(p);
            for (size_t t; all_ok.load(std::memory_order_relaxed) && (t = next.fetch_add(1)) < tasks.size();) {
                auto [kk, j] = tasks[t];
                for (size_t q = 0; q < xs.size(); ++q) ptrs[q] = &subs[q][kk][j];
                if (!combine(ptrs, xs, pts, p, out[kk][j], last)) all_ok = false;
            }
        };
        parallel_for(threads > 1 ? std::min<int>(threads, (int)tasks.size()) : 1, work);
        bool ok = all_ok;
        if (ok) {
            hint[m] = N;
            return out;
        }
    }
    return std::nullopt;
}

// ---------------------------------------------------------------- numerators modulo p

// nmod_mpoly in the parameters t_0..t_{k-1} (lex), with RAII.
struct NM {
    nmod_mpoly_t p;
    const nmod_mpoly_ctx_struct* ctx;
    explicit NM(const nmod_mpoly_ctx_t c) : ctx(c) { nmod_mpoly_init(p, c); }
    NM(const NM& o) : ctx(o.ctx) { nmod_mpoly_init(p, ctx); nmod_mpoly_set(p, o.p, ctx); }
    NM& operator=(const NM& o) { nmod_mpoly_set(p, o.p, ctx); return *this; }
    ~NM() { nmod_mpoly_clear(p, ctx); }
};

// A nested function as a reduced fraction num/den of polynomials in t_depth..t_{k-1}.
void nest_frac(const Nest& n, int depth, const nmod_mpoly_ctx_t ctx, NM& num, NM& den) {
    if (n.leaf) {
        nmod_mpoly_set_ui(num.p, n.v, ctx);
        nmod_mpoly_one(den.p, ctx);
        return;
    }
    std::vector<NM> a, b;  // children: num coefficients first, then den coefficients
    for (const auto* list : {&n.num, &n.den})
        for (const Nest& c : *list) {
            a.emplace_back(ctx);
            b.emplace_back(ctx);
            nest_frac(c, depth + 1, ctx, a.back(), b.back());
        }
    NM C(ctx), g(ctx), q(ctx), t(ctx), x(ctx);
    nmod_mpoly_one(C.p, ctx);
    for (NM& d : b) {
        if (nmod_mpoly_is_one(d.p, ctx) || nmod_mpoly_divides(q.p, C.p, d.p, ctx)) continue;
        nmod_mpoly_gcd(g.p, C.p, d.p, ctx);
        nmod_mpoly_divides(q.p, d.p, g.p, ctx);
        nmod_mpoly_mul(C.p, C.p, q.p, ctx);
    }
    nmod_mpoly_gen(x.p, depth, ctx);
    nmod_mpoly_zero(num.p, ctx);
    nmod_mpoly_zero(den.p, ctx);
    // num/den are coprime over F_p(t_{depth+1}, ...)[t_depth]: a common factor lies in the
    // deeper parameters and divides C, so g = gcd(C, every coefficient piece).
    bool cleared = !nmod_mpoly_is_one(C.p, ctx);
    nmod_mpoly_set(g.p, C.p, ctx);
    size_t nn = n.num.size();
    for (size_t i = 0; i < a.size(); ++i) {
        NM& acc = i < nn ? num : den;
        size_t deg = i < nn ? i : i - nn;
        if (cleared) {
            nmod_mpoly_divides(q.p, C.p, b[i].p, ctx);
            nmod_mpoly_mul(t.p, a[i].p, q.p, ctx);
        } else {
            nmod_mpoly_set(t.p, a[i].p, ctx);
        }
        if (cleared && !nmod_mpoly_is_one(g.p, ctx) && !nmod_mpoly_is_zero(t.p, ctx)) nmod_mpoly_gcd(g.p, g.p, t.p, ctx);
        if (deg) {
            nmod_mpoly_pow_ui(q.p, x.p, deg, ctx);
            nmod_mpoly_mul(t.p, t.p, q.p, ctx);
        }
        nmod_mpoly_add(acc.p, acc.p, t.p, ctx);
    }
    if (cleared && !nmod_mpoly_is_one(g.p, ctx) && !nmod_mpoly_is_zero(g.p, ctx)) {
        nmod_mpoly_divides(num.p, num.p, g.p, ctx);
        nmod_mpoly_divides(den.p, den.p, g.p, ctx);
    }
}

// Per element, the numerators P_j of its terms over the common monic denominator L (the lcm
// of the term denominators), then L itself: per row, (parameter exponents, coefficient).
using PolyRows = std::vector<std::vector<std::pair<std::vector<uint32_t>, uint32_t>>>;
PolyRows numerators(const Values& v, int k, uint32_t p) {
    nmod_mpoly_ctx_t ctx;
    nmod_mpoly_ctx_init(ctx, k, ORD_LEX, p);
    PolyRows rows;
    std::vector<ulong> e(k);
    auto dump = [&](const NM& f) {
        std::vector<std::pair<std::vector<uint32_t>, uint32_t>> r;
        for (slong t = 0; t < nmod_mpoly_length(f.p, ctx); ++t) {
            nmod_mpoly_get_term_exp_ui(e.data(), f.p, t, ctx);
            r.push_back({std::vector<uint32_t>(e.begin(), e.end()), (uint32_t)nmod_mpoly_get_term_coeff_ui(f.p, t, ctx)});
        }
        std::sort(r.begin(), r.end());
        return r;
    };
    {
        for (const auto& el : v) {
            std::vector<NM> N, D;
            for (const Nest& nd : el) {
                N.emplace_back(ctx);
                D.emplace_back(ctx);
                nest_frac(nd, 0, ctx, N.back(), D.back());
            }
            NM Lc(ctx), g(ctx), q(ctx);
            nmod_mpoly_one(Lc.p, ctx);
            for (NM& d : D) {
                if (nmod_mpoly_divides(q.p, Lc.p, d.p, ctx)) continue;
                nmod_mpoly_gcd(g.p, Lc.p, d.p, ctx);
                nmod_mpoly_divides(q.p, d.p, g.p, ctx);
                nmod_mpoly_mul(Lc.p, Lc.p, q.p, ctx);
            }
            nmod_mpoly_make_monic(Lc.p, Lc.p, ctx);
            for (size_t j = 0; j < N.size(); ++j) {
                nmod_mpoly_divides(q.p, Lc.p, D[j].p, ctx);
                nmod_mpoly_mul(q.p, q.p, N[j].p, ctx);
                rows.push_back(dump(q));
            }
            rows.push_back(dump(Lc));
        }
    }
    nmod_mpoly_ctx_clear(ctx);
    return rows;
}

// ---------------------------------------------------------------- sparse primes

// Zippel-style interpolation with the supports learned on the first prime. The outer
// parameters t_1..t_{k-1} take geometric values beta_i = (w_1^i, ..., w_{k-1}^i); at each
// beta_i only t_0 is reconstructed (dense, univariate), giving per element the numerators over
// a denominator monic in t_0. The true numerators are those times lambda(beta_i), lambda the
// leading coefficient in t_0 of the common denominator L; every t_0-coefficient of a numerator
// is then a polynomial in t_1..t_{k-1} with known support, found from as many values as terms
// by a transposed Vandermonde solve. lambda itself (monic: L is lex-monic) is a monomial, or
// comes from one small linear system per element.

struct NPoly {  // nmod_poly with RAII
    nmod_poly_t p;
    explicit NPoly(ulong n) { nmod_poly_init(p, n); }
    NPoly(const NPoly& o) { nmod_poly_init_mod(p, o.p->mod); nmod_poly_set(p, o.p); }
    ~NPoly() { nmod_poly_clear(p); }
};

struct Group {  // the t_0^e0 coefficient of a row: its support in t_1..t_{k-1}
    uint32_t e0;
    std::vector<std::vector<uint32_t>> rest;
};

struct SparsePlan {
    struct El {
        size_t first = 0, nterms = 0;  // rows first..first+nterms-1 are the P_j, row first+nterms is L
        uint32_t dL = 0;
        size_t lam_group = 0;          // the group of L at t_0^dL (lambda)
        // Partner sets for lambda's system, smallest first: (row, group) coefficients Q with
        // Q = lambda * (known values) and gcd(lambda, Q, ...) = 1 over the set.
        std::vector<std::vector<std::pair<size_t, size_t>>> candidates;
        // A monomial m dividing lambda and every partner (content shared by all coefficients
        // of the element): the system is solved for lambda / m and partners / m.
        std::vector<uint32_t> common;
    };
    std::vector<El> els;
    std::vector<std::vector<Group>> groups;  // per row, by e0
    size_t M = 0;                            // values of beta needed (the check point excluded)
    bool ok = false;
};

// The t_0^e0 coefficient of a row as a polynomial in t_1..t_{k-1} modulo p.
void group_poly(NM& f, const std::vector<std::pair<std::vector<uint32_t>, uint32_t>>& row, uint32_t e0, int k) {
    std::vector<ulong> e(k - 1);
    nmod_mpoly_zero(f.p, f.ctx);
    for (const auto& [ex, c] : row) {
        if (ex[0] != e0) continue;
        for (int r = 1; r < k; ++r) e[r - 1] = ex[r];
        nmod_mpoly_push_term_ui_ui(f.p, c, e.data(), f.ctx);
    }
    nmod_mpoly_sort_terms(f.p, f.ctx);
    nmod_mpoly_combine_like_terms(f.p, f.ctx);
}

// rows: the first prime's numerators (modulo p1), for the coprimality of lambda's partners.
SparsePlan make_plan(const std::vector<std::vector<std::vector<uint32_t>>>& support,
                     const std::vector<std::vector<std::vector<uint32_t>>>& exps, int k, const PolyRows& rows, uint32_t p1) {
    SparsePlan P;
    if (k < 2) return P;
    P.groups.resize(support.size());
    for (size_t r = 0; r < support.size(); ++r) {
        std::map<uint32_t, std::vector<std::vector<uint32_t>>> by;
        for (const auto& e : support[r]) by[e[0]].push_back(std::vector<uint32_t>(e.begin() + 1, e.end()));
        for (auto& [e0, rest] : by) {
            std::sort(rest.begin(), rest.end());
            P.groups[r].push_back({e0, std::move(rest)});
        }
    }
    size_t r = 0;
    for (const auto& el : exps) {
        SparsePlan::El E;
        E.first = r;
        E.nterms = el.size();
        size_t lr = r + el.size();
        if (lr >= support.size() || P.groups[lr].empty()) return P;
        E.lam_group = P.groups[lr].size() - 1;  // the largest e0
        E.dL = P.groups[lr][E.lam_group].e0;
        size_t nlam = P.groups[lr][E.lam_group].rest.size();
        if (nlam > 1) {
            // Partners Q with Q = lambda * (known values) and gcd(lambda, partners) = 1, else the
            // system has a family of solutions: single coprime partners if there are any, else a
            // set chosen greedily (no factor of lambda divides every coefficient of the element:
            // the lcm L has no content). Smallest systems first.
            std::vector<std::pair<size_t, std::pair<size_t, size_t>>> cand;
            for (size_t q = r; q <= lr; ++q)
                for (size_t g = 0; g < P.groups[q].size(); ++g)
                    if (!(q == lr && g == E.lam_group)) cand.push_back({P.groups[q][g].rest.size() + nlam - 1, {q, g}});
            std::sort(cand.begin(), cand.end());
            nmod_mpoly_ctx_t ctx;
            nmod_mpoly_ctx_init(ctx, k - 1, ORD_LEX, p1);
            {
                NM lam(ctx), Q(ctx), g(ctx);
                group_poly(lam, rows[lr], E.dL, k);
                for (size_t c = 0; c < cand.size() && E.candidates.size() < 3; ++c) {
                    auto [q, gi] = cand[c].second;
                    group_poly(Q, rows[q], P.groups[q][gi].e0, k);
                    if (nmod_mpoly_is_zero(Q.p, ctx)) continue;
                    nmod_mpoly_gcd(g.p, Q.p, lam.p, ctx);
                    if (nmod_mpoly_is_ui(g.p, ctx)) {
                        E.candidates.push_back({cand[c].second});
                        P.M = std::max(P.M, cand[c].first + 1);
                    }
                }
                if (E.candidates.empty()) {
                    NM h(ctx);
                    nmod_mpoly_set(g.p, lam.p, ctx);
                    std::vector<std::pair<size_t, size_t>> set;
                    size_t unknowns = nlam - 1, largest = 0;
                    for (size_t c = 0; c < cand.size() && !nmod_mpoly_is_ui(g.p, ctx) && set.size() < 64; ++c) {
                        auto [q, gi] = cand[c].second;
                        group_poly(Q, rows[q], P.groups[q][gi].e0, k);
                        if (nmod_mpoly_is_zero(Q.p, ctx)) continue;
                        nmod_mpoly_gcd(h.p, g.p, Q.p, ctx);
                        if (nmod_mpoly_total_degree_si(h.p, ctx) < nmod_mpoly_total_degree_si(g.p, ctx)) {
                            set.push_back(cand[c].second);
                            unknowns += P.groups[q][gi].rest.size();
                            largest = std::max(largest, P.groups[q][gi].rest.size());
                            nmod_mpoly_swap(g.p, h.p, ctx);
                        }
                    }
                    if (!nmod_mpoly_is_ui(g.p, ctx) && nmod_mpoly_length(g.p, ctx) == 1) {
                        std::vector<ulong> me(k - 1);
                        nmod_mpoly_get_term_exp_ui(me.data(), g.p, 0, ctx);
                        E.common.assign(me.begin(), me.end());
                        nmod_mpoly_one(g.p, ctx);
                    }
                    if (nmod_mpoly_is_ui(g.p, ctx)) {
                        // Each partner's unknowns occur only in its own equations (one per point).
                        P.M = std::max(P.M, std::max((unknowns + set.size() - 1) / set.size(), largest + nlam - 1) + 1);
                        E.candidates.push_back(std::move(set));
                    }
                }
            }
            nmod_mpoly_ctx_clear(ctx);
            if (E.candidates.empty()) return P;
        }
        for (size_t q = r; q <= lr; ++q)
            for (const Group& g : P.groups[q]) P.M = std::max(P.M, g.rest.size());
        P.els.push_back(std::move(E));
        r = lr + 1;
    }
    P.ok = r == support.size();
    return P;
}

// c with sum_e c_e w_e^i = v_i for i = 1..n (w distinct, nonzero): c_e = (sum_j q_j v_{j+1}) /
// (w_e Q_e(w_e)), Q_e = prod_{e' != e} (z - w_e').
bool transposed_vandermonde(const std::vector<ulong>& w, const ulong* v, ulong p, std::vector<ulong>& c) {
    const size_t n = w.size();
    nmod_t mod;
    nmod_init(&mod, p);
    std::vector<ulong> M(n + 1, 0), q(n);
    M[0] = 1;  // prod (z - w_e), low to high
    for (size_t e = 0; e < n; ++e) {
        for (size_t d = e + 2; d-- > 0;) {  // d = e + 1 .. 0
            ulong up = d ? M[d - 1] : 0;
            M[d] = nmod_sub(up, nmod_mul(w[e], M[d], mod), mod);
        }
    }
    c.assign(n, 0);
    for (size_t e = 0; e < n; ++e) {
        ulong carry = 0;  // synthetic division of M by (z - w_e)
        for (size_t d = n; d >= 1; --d) {
            carry = nmod_add(M[d], nmod_mul(carry, w[e], mod), mod);
            q[d - 1] = carry;
        }
        ulong num = 0, qe = 0;
        for (size_t d = 0; d < n; ++d) num = nmod_add(num, nmod_mul(q[d], v[d], mod), mod);
        for (size_t d = n; d-- > 0;) qe = nmod_add(nmod_mul(qe, w[e], mod), q[d], mod);
        ulong den = nmod_mul(qe, w[e], mod);
        if (!den) return false;
        c[e] = nmod_mul(num, n_invmod(den, p), mod);
    }
    return true;
}

// Solves A x = b modulo p, A with at least as many rows as columns (Gauss-Jordan); false
// unless the solution exists and is unique.
bool solve_dense(std::vector<std::vector<ulong>> A, std::vector<ulong> b, ulong p, std::vector<ulong>& x) {
    const size_t m = b.size(), n = A.empty() ? 0 : A[0].size();
    nmod_t mod;
    nmod_init(&mod, p);
    for (size_t c = 0; c < n; ++c) {
        size_t piv = c;
        while (piv < m && !A[piv][c]) ++piv;
        if (piv == m) return false;
        std::swap(A[piv], A[c]);
        std::swap(b[piv], b[c]);
        ulong inv = n_invmod(A[c][c], p);
        for (size_t j = c; j < n; ++j) A[c][j] = nmod_mul(A[c][j], inv, mod);
        b[c] = nmod_mul(b[c], inv, mod);
        for (size_t r = 0; r < m; ++r) {
            if (r == c || !A[r][c]) continue;
            ulong f = A[r][c];
            for (size_t j = c; j < n; ++j) A[r][j] = nmod_sub(A[r][j], nmod_mul(f, A[c][j], mod), mod);
            b[r] = nmod_sub(b[r], nmod_mul(f, b[c], mod), mod);
        }
    }
    for (size_t r = n; r < m; ++r)
        if (b[r]) return false;  // inconsistent
    b.resize(n);
    x = std::move(b);
    return true;
}

ulong mono_at(const std::vector<uint32_t>& e, const std::vector<ulong>& base, ulong p, ulong pinv) {
    ulong v = 1;
    for (size_t r = 0; r < e.size(); ++r)
        if (e[r]) v = n_mulmod2_preinv(v, n_powmod2_ui_preinv(base[r], e[r], p, pinv), p, pinv);
    return v;
}

// The rows of one prime from the plan (nullopt: an unlucky prime or point; the caller then
// reconstructs densely).
std::optional<PolyRows> sparse_prime(const Learned& L, const std::vector<MParamPoly>& in, uint32_t p, int k, const SparsePlan& P,
                                     const std::vector<size_t>& needs, size_t max_points, std::mt19937_64& rng,
                                     const std::vector<uint32_t>& tail = {}) {
    const ulong pinv = n_preinvert_limb(p);
    nmod_t mod;
    nmod_init(&mod, p);
    const size_t npts = P.M + 1;  // the last point checks
    // Geometric points; monomial values w_e = prod omega_r^e_r distinct within every group.
    std::vector<ulong> omega(k - 1);
    std::vector<std::vector<std::vector<ulong>>> W(P.groups.size());  // [row][group][term]
    bool distinct = false;
    for (int attempt = 0; attempt < 4 && !distinct; ++attempt) {
        for (auto& o : omega) o = (ulong)(rng() % (p - 3)) + 2;
        distinct = true;
        for (size_t r = 0; r < P.groups.size() && distinct; ++r) {
            W[r].assign(P.groups[r].size(), {});
            for (size_t g = 0; g < P.groups[r].size() && distinct; ++g) {
                for (const auto& e : P.groups[r][g].rest) W[r][g].push_back(mono_at(e, omega, p, pinv));
                std::vector<ulong> sorted = W[r][g];
                std::sort(sorted.begin(), sorted.end());
                distinct = std::adjacent_find(sorted.begin(), sorted.end()) == sorted.end();
            }
        }
    }
    if (!distinct) return std::nullopt;
    // At each beta_i: per row, the coefficients in t_0 of the numerator over the monic-in-t_0
    // denominator (L's row: that denominator).
    std::vector<std::vector<std::vector<ulong>>> K(npts);  // [i][row] -> coefficients in t_0
    std::vector<size_t> sh0;
    for (size_t i = 0; i < npts; ++i) {
        check_deadline();
        std::vector<uint32_t> point(k + tail.size(), 0);  // the parameters after t_{k-1} are fixed to `tail`
        for (int r = 1; r < k; ++r) point[r] = (uint32_t)n_powmod2_ui_preinv(omega[r - 1], i + 1, p, pinv);
        for (size_t r = 0; r < tail.size(); ++r) point[k + r] = tail[r];
        std::vector<size_t> hint = needs;
        std::mt19937_64 r2(rng());
        auto res = rec(L, in, p, 1, point, r2, max_points, hint, true, 1);
        if (!res) return std::nullopt;
        auto sh = shape(*res);
        if (i == 0) sh0 = sh;
        else if (sh != sh0) return std::nullopt;
        K[i].resize(P.groups.size());
        for (size_t el = 0; el < P.els.size(); ++el) {
            const auto& E = P.els[el];
            const auto& terms = (*res)[el];
            if (terms.size() != E.nterms) return std::nullopt;
            std::vector<NPoly> num, den;
            NPoly Lc(p), q(p), t(p);
            nmod_poly_one(Lc.p);
            for (const Nest& nd : terms) {
                num.emplace_back(p);
                den.emplace_back(p);
                if (nd.leaf) {
                    nmod_poly_set_coeff_ui(num.back().p, 0, nd.v);
                    nmod_poly_one(den.back().p);
                } else {
                    for (size_t d = 0; d < nd.num.size(); ++d) nmod_poly_set_coeff_ui(num.back().p, d, nd.num[d].v);
                    for (size_t d = 0; d < nd.den.size(); ++d) nmod_poly_set_coeff_ui(den.back().p, d, nd.den[d].v);
                }
                nmod_poly_gcd(t.p, Lc.p, den.back().p);
                nmod_poly_div(q.p, den.back().p, t.p);
                nmod_poly_mul(Lc.p, Lc.p, q.p);
            }
            nmod_poly_make_monic(Lc.p, Lc.p);
            if ((uint32_t)nmod_poly_degree(Lc.p) != E.dL) return std::nullopt;
            auto put = [&](size_t row, const nmod_poly_t f) {
                auto& out = K[i][row];
                out.assign((size_t)std::max<slong>(nmod_poly_length(f), 0), 0);
                for (slong d = 0; d < nmod_poly_length(f); ++d) out[d] = nmod_poly_get_coeff_ui(f, d);
            };
            for (size_t j = 0; j < E.nterms; ++j) {
                nmod_poly_div(q.p, Lc.p, den[j].p);
                nmod_poly_mul(q.p, q.p, num[j].p);
                put(E.first + j, q.p);
            }
            put(E.first + E.nterms, Lc.p);
        }
    }
    auto kval = [&](size_t i, size_t row, uint32_t e0) -> ulong { return e0 < K[i][row].size() ? K[i][row][e0] : 0; };
    PolyRows rows(P.groups.size());
    std::vector<ulong> lam(npts), vals(npts), coef;
    for (const auto& E : P.els) {
        const size_t lr = E.first + E.nterms;
        const Group& lg = P.groups[lr][E.lam_group];
        const auto& wl = W[lr][E.lam_group];
        size_t lead = lg.rest.size() - 1;  // lex-largest exponent: coefficient 1
        // lambda(beta_i), i = 1..npts
        if (lg.rest.size() == 1) {
            for (size_t i = 0; i < npts; ++i) lam[i] = n_powmod2_ui_preinv(wl[0], i + 1, p, pinv);
        } else {
            bool solved = false;
            // With a common monomial m, the unknowns are those of lambda / m and partners / m: their
            // monomial values are w_e / w_m, and lambda = m * (lambda / m).
            ulong wm = 1;
            if (!E.common.empty()) {
                wm = mono_at(E.common, omega, p, pinv);
                if (!wm) return std::nullopt;
            }
            const ulong wm_inv = n_invmod(wm, p);
            auto shifted = [&](const std::vector<ulong>& w) {
                std::vector<ulong> out(w.size());
                for (size_t e = 0; e < w.size(); ++e) out[e] = nmod_mul(w[e], wm_inv, mod);
                return out;
            };
            const std::vector<ulong> wls = E.common.empty() ? wl : shifted(wl);
            for (const auto& set : E.candidates) {
                // Unknowns: the coefficients of every partner, then those of lambda but its lead;
                // per point, one equation per partner: Q(beta) - k(beta) lambda(beta) = 0.
                size_t nq = 0, nl = wl.size() - 1;
                size_t largest = 0;
                for (auto [row, g] : set) {
                    nq += W[row][g].size();
                    largest = std::max(largest, W[row][g].size());
                }
                // Each partner's unknowns occur only in its own equations (one per point).
                const size_t n = nq + nl, pts_needed = std::max((n + set.size() - 1) / set.size(), largest + nl);
                if (pts_needed > P.M) continue;
                std::vector<std::vector<ulong>> A;
                std::vector<ulong> b, x;
                for (size_t i = 0; i < pts_needed; ++i) {
                    size_t off = 0;
                    for (auto [row, g] : set) {
                        const std::vector<ulong> wq = E.common.empty() ? W[row][g] : shifted(W[row][g]);
                        ulong kv = kval(i, row, P.groups[row][g].e0);
                        std::vector<ulong> eq(n, 0);
                        for (size_t e = 0; e < wq.size(); ++e) eq[off + e] = n_powmod2_ui_preinv(wq[e], i + 1, p, pinv);
                        off += wq.size();
                        ulong rhs = 0;
                        for (size_t e = 0, c = nq; e < wls.size(); ++e) {
                            ulong m = n_powmod2_ui_preinv(wls[e], i + 1, p, pinv);
                            if (e == lead) rhs = nmod_mul(kv, m, mod);
                            else eq[c++] = nmod_neg(nmod_mul(kv, m, mod), mod);
                        }
                        A.push_back(std::move(eq));
                        b.push_back(rhs);
                    }
                }
                if (!solve_dense(std::move(A), std::move(b), p, x)) continue;
                for (size_t i = 0; i < npts; ++i) {
                    ulong v = n_powmod2_ui_preinv(wl[lead], i + 1, p, pinv);
                    for (size_t e = 0, c = nq; e < wl.size(); ++e)
                        if (e != lead) v = nmod_add(v, nmod_mul(x[c++], n_powmod2_ui_preinv(wl[e], i + 1, p, pinv), mod), mod);
                    lam[i] = v;
                }
                solved = true;
                break;
            }
            if (!solved) return std::nullopt;
        }
        for (size_t i = 0; i < npts; ++i)
            if (!lam[i]) return std::nullopt;
        // Every group of every row of the element: values lambda * K, solved, checked at npts.
        for (size_t row = E.first; row <= lr; ++row) {
            std::vector<std::pair<std::vector<uint32_t>, uint32_t>> out;
            size_t maxe0 = 0;
            for (size_t i = 0; i < npts; ++i) maxe0 = std::max(maxe0, K[i][row].size());
            std::vector<char> covered(maxe0 + 1, 0);
            for (size_t g = 0; g < P.groups[row].size(); ++g) {
                const Group& G = P.groups[row][g];
                const auto& w = W[row][g];
                const size_t n = w.size();
                if (G.e0 <= maxe0) covered[G.e0] = 1;
                for (size_t i = 0; i < npts; ++i) vals[i] = nmod_mul(lam[i], kval(i, row, G.e0), mod);
                if (!transposed_vandermonde(w, vals.data(), p, coef)) return std::nullopt;
                ulong chk = 0;  // at the last point
                for (size_t e = 0; e < n; ++e)
                    chk = nmod_add(chk, nmod_mul(coef[e], n_powmod2_ui_preinv(w[e], npts, p, pinv), mod), mod);
                if (chk != vals[npts - 1]) return std::nullopt;
                for (size_t e = 0; e < n; ++e) {
                    if (!coef[e]) continue;
                    std::vector<uint32_t> ex{G.e0};
                    ex.insert(ex.end(), G.rest[e].begin(), G.rest[e].end());
                    out.push_back({std::move(ex), (uint32_t)coef[e]});
                }
            }
            for (size_t i = 0; i < npts; ++i)  // nothing outside the learned support
                for (size_t e0 = 0; e0 < K[i][row].size(); ++e0)
                    if (K[i][row][e0] && !covered[e0]) return std::nullopt;
            std::sort(out.begin(), out.end());
            rows[row] = std::move(out);
        }
    }
    return rows;
}

// The first prime's rows for the parameters t_0..t_{k-1} (the others fixed to `tail`), by
// Zippel's variable-by-variable learning: with s = t_{k-1}, the rows in t_0..t_{k-2} at one
// value of s give the supports; further values of s are evaluated sparsely with them. Each
// coefficient is then C(s) / mu(s), mu the leading coefficient of L in t_0..t_{k-2} (L is
// lex-monic): mu is the lcm of the reconstructed denominators (no factor of mu divides every
// coefficient), and the C are interpolated. Up to two parameters: dense recursion.
struct Learn {
    PolyRows rows;
    std::vector<size_t> needs;  // needs[1]: points in t_0
};

std::optional<Learn> learn_rows(const Learned& L, const std::vector<MParamPoly>& in, uint32_t p, int k,
                                const std::vector<uint32_t>& tail, size_t max_points, std::mt19937_64& rng, int threads) {
    const int ktot = k + (int)tail.size();
    if (k <= 2) {
        std::vector<uint32_t> point(ktot, 0);
        for (size_t r = 0; r < tail.size(); ++r) point[k + r] = tail[r];
        std::vector<size_t> hint(ktot + 1, 0);
        auto v = rec(L, in, p, k, point, rng, max_points, hint, false, threads);
        if (!v) return std::nullopt;
        Learn out;
        out.rows = numerators(*v, k, p);
        out.needs.assign(ktot + 1, 0);
        for (auto& el : *v)
            for (auto& nd : el) level_needs(nd, 1, k, out.needs);
        for (int l = 1; l <= k; ++l) out.needs[l] += 1;
        return out;
    }
    auto fresh = [&]() { return (uint32_t)(rng() % (p - 1)) + 1; };
    std::vector<uint32_t> tail0{fresh()};
    tail0.insert(tail0.end(), tail.begin(), tail.end());
    auto base = learn_rows(L, in, p, k - 1, tail0, max_points, rng, threads);
    if (!base) return std::nullopt;
    std::vector<std::vector<std::vector<uint32_t>>> support;
    for (auto& row : base->rows) {
        support.emplace_back();
        for (auto& [e, c] : row) support.back().push_back(e);
    }
    SparsePlan plan = make_plan(support, L.exps, k - 1, base->rows, p);
    if (!plan.ok) return std::nullopt;
    // Values of every coefficient (row r, support position q) at the values of s.
    std::vector<ulong> S{tail0[0]};
    std::vector<std::vector<std::vector<ulong>>> V(support.size());  // [r][q][point]
    auto add_values = [&](const PolyRows& rows) {
        for (size_t r = 0; r < support.size(); ++r) {
            if (V[r].empty()) V[r].resize(support[r].size());
            size_t at = 0;
            std::vector<ulong> col(support[r].size(), 0);
            for (auto& [e, c] : rows[r]) {
                while (at < support[r].size() && support[r][at] < e) ++at;
                if (at == support[r].size() || support[r][at] != e) return false;
                col[at] = c;
            }
            for (size_t q = 0; q < col.size(); ++q) V[r][q].push_back(col[q]);
        }
        return true;
    };
    if (!add_values(base->rows)) return std::nullopt;
    // Values of s are added in batches until the probes (every coefficient of the
    // denominator rows, a few of every other row) reconstruct as rational functions of s;
    // mu is the lcm of their denominators. Then one pass over all coefficients, in parallel:
    // value * mu interpolates, checked at the last value (else more values of s).
    std::vector<std::pair<size_t, size_t>> probes;
    for (const auto& E : plan.els) {
        const size_t lr = E.first + E.nterms;
        for (size_t c = 0; c < V[lr].size(); ++c) probes.push_back({lr, c});
        for (size_t r = E.first; r < lr; ++r)
            for (size_t c = 0; c < V[r].size(); c += std::max<size_t>(1, V[r].size() / 3)) probes.push_back({r, c});
    }
    size_t failures = 0, target = 8;
    auto more_values = [&](size_t upto) {
        while (S.size() < upto) {
            check_deadline();
            if (failures > S.size() + 10) return false;
            size_t want = upto - S.size();
            std::vector<uint32_t> ss;
            while (ss.size() < want) {
                uint32_t v = fresh();
                if (std::find(S.begin(), S.end(), (ulong)v) == S.end() && std::find(ss.begin(), ss.end(), v) == ss.end()) ss.push_back(v);
            }
            std::vector<uint64_t> seeds(ss.size());
            for (auto& sd : seeds) sd = rng();
            std::vector<std::optional<PolyRows>> got(ss.size());
            std::atomic<size_t> next{0};
            parallel_for(std::min<int>(std::max(1, threads), (int)ss.size()), [&](int) {
                for (size_t q; (q = next.fetch_add(1)) < ss.size();) {
                    std::vector<uint32_t> tl{ss[q]};
                    tl.insert(tl.end(), tail.begin(), tail.end());
                    std::mt19937_64 r2(seeds[q]);
                    got[q] = sparse_prime(L, in, p, k - 1, plan, base->needs, max_points, r2, tl);
                }
            });
            for (size_t q = 0; q < ss.size(); ++q) {
                if (!got[q] || !add_values(*got[q])) { ++failures; continue; }
                S.push_back(ss[q]);
            }
        }
        return true;
    };
    const ulong pinv = n_preinvert_limb(p);
    while (target <= max_points) {
        if (!more_values(target + 2)) return std::nullopt;
        const size_t N = S.size() - 2;  // reconstruction values; two check values
        InterpPoints pts(S.data(), (slong)N, p);
        NPoly mu(p), num(p), den(p), g(p), q(p);
        nmod_poly_one(mu.p);
        bool ok = true;
        for (auto [r, c] : probes) {
            if (!rational_reconstruct(num.p, den.p, pts, V[r][c].data())) { ok = false; break; }
            for (size_t i = N; i < S.size() && ok; ++i) {
                ulong dv = nmod_poly_evaluate_nmod(den.p, S[i]);
                ok = dv && n_mulmod2_preinv(nmod_poly_evaluate_nmod(num.p, S[i]), n_invmod(dv, p), p, pinv) == V[r][c][i];
            }
            if (!ok) break;
            nmod_poly_gcd(g.p, mu.p, den.p);
            nmod_poly_div(q.p, den.p, g.p);
            nmod_poly_mul(mu.p, mu.p, q.p);
        }
        if (!ok) { target += std::max<size_t>(4, target / 2); continue; }
        // All coefficients times mu: polynomials in s, interpolated at all but the last value.
        const size_t M = S.size() - 1;
        InterpPoints all(S.data(), (slong)M, p);
        std::vector<ulong> muv(S.size());
        for (size_t i = 0; i < S.size(); ++i) muv[i] = nmod_poly_evaluate_nmod(mu.p, S[i]);
        Learn out;
        out.needs = base->needs;
        out.needs.resize(ktot + 1, 0);
        out.rows.assign(support.size(), {});
        std::atomic<bool> all_ok{true};
        std::atomic<size_t> next{0};
        parallel_for(std::max(1, threads), [&](int) {
            NPoly f(p);
            std::vector<ulong> y(S.size());
            for (size_t r; all_ok && (r = next.fetch_add(1)) < V.size();) {
                auto& row = out.rows[r];
                for (size_t c = 0; c < V[r].size() && all_ok; ++c) {
                    for (size_t i = 0; i < S.size(); ++i) y[i] = n_mulmod2_preinv(V[r][c][i], muv[i], p, pinv);
                    all.interpolate(f.p, y.data());
                    if (nmod_poly_evaluate_nmod(f.p, S[M]) != y[M]) { all_ok = false; break; }
                    for (slong d = 0; d <= nmod_poly_degree(f.p); ++d) {
                        ulong cf = nmod_poly_get_coeff_ui(f.p, d);
                        if (!cf) continue;
                        std::vector<uint32_t> e = support[r][c];
                        e.push_back((uint32_t)d);
                        row.push_back({std::move(e), (uint32_t)cf});
                    }
                }
                std::sort(row.begin(), row.end());
            }
        });
        if (all_ok) return out;
        target += std::max<size_t>(4, target / 2);
    }
    return std::nullopt;
}

}  // namespace

std::optional<std::vector<QPoly>> groebner_parameters(const std::vector<QPoly>& input, int n, int k, OrderSpec order) {
    if (k < 1) throw UnsupportedDomainError("groebner_parameters: bad arguments");
    std::vector<MParamPoly> in = prepare_k(input, n, k);
    if (in.empty()) return std::vector<QPoly>{};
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
    // Points per level: dense reconstruction is at most two-dimensional (the first prime learns
    // further parameters one by one, later primes are sparse in them).
    const size_t max_points = k == 1 ? 1024 : 512;
    Lift lift;
    std::vector<size_t> layout;              // Nest shape of the accepted primes
    std::vector<size_t> needs;               // points per level, from the first accepted prime
    SparsePlan plan;                         // supports of the first accepted prime: later primes sparse
    std::vector<std::vector<std::vector<uint32_t>>> support;  // per row: parameter exponents
    long good = 0, bad = 0, used = 0;
    bool witnesses_ok = false;
    // Rows: per element, one per term (its numerator P_j) and the denominator L last.
    auto value_at = [&](const std::vector<Num>& row, size_t r, const std::vector<uint32_t>& a, uint32_t p, bool& ok) {
        ulong pinv = n_preinvert_limb(p);
        uint64_t v = 0;
        for (size_t q = 0; q < row.size(); ++q) {
            const Num& c = row[q];
            if (c.is_zero()) continue;
            ulong d = fmpz_fdiv_ui(fmpq_denref(c.re()), p);
            if (d == 0) { ok = false; return (uint64_t)0; }
            uint64_t t = n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(c.re()), p), n_invmod(d, p), p, pinv);
            for (int j2 = 0; j2 < k; ++j2)
                if (support[r][q][j2]) t = n_mulmod2_preinv(t, n_powmod2_ui_preinv(a[j2], support[r][q][j2], p, pinv), p, pinv);
            v = (v + t) % p;
        }
        return v;
    };
    for (int round = 0; round < 10000; ++round) {
        check_deadline();
        if (witnesses_ok) {
            std::vector<std::vector<Num>> cand;
            if (lift.reconstruct(cand, threads)) {
                // Check at a fresh prime and point by an independent run: P_j / L against the basis.
                uint32_t pv = take_prime();
                auto av = random_point(pv);
                auto sp = specialise_k(in, pv, av);
                bool vf = L.fglm;
                std::vector<ModPoly> gv = run_mod_target(as_qpolys(sp), n, order, pv, nullptr, threads, 0, false, vf);
                bool same = gv.size() == L.exps.size();
                size_t r = 0;
                for (size_t kk = 0; kk < L.exps.size() && same; ++kk) {
                    std::map<std::vector<uint32_t>, uint32_t> got;
                    for (auto& t : gv[kk]) got[t.exp] = t.coeff;
                    size_t rl = r + L.exps[kk].size();  // the row of L
                    bool ok = true;
                    uint64_t lv = value_at(cand[rl], rl, av, pv, ok);
                    if (!ok || lv == 0) { same = false; break; }
                    uint64_t linv = n_invmod(lv, pv);
                    for (size_t j = 0; j < L.exps[kk].size() && same; ++j, ++r) {
                        uint64_t v = value_at(cand[r], r, av, pv, ok) * linv % pv;
                        auto it = got.find(L.exps[kk][j]);
                        uint64_t w = it == got.end() ? 0 : it->second;
                        if (!ok || v != w) same = false;
                        if (it != got.end()) got.erase(it);
                    }
                    ++r;  // past L
                    if (!got.empty()) same = false;
                }
                if (same) {
                    std::vector<QPoly> out;
                    size_t r2 = 0;
                    for (size_t kk = 0; kk < L.exps.size(); ++kk) {
                        QPoly f;
                        for (size_t j = 0; j < L.exps[kk].size(); ++j, ++r2)
                            for (size_t q = 0; q < cand[r2].size(); ++q) {
                                if (cand[r2][q].is_zero()) continue;
                                std::vector<uint32_t> e(L.exps[kk][j]);
                                e.insert(e.end(), support[r2][q].begin(), support[r2][q].end());
                                f.push_back({std::move(e), cand[r2][q]});
                            }
                        ++r2;
                        out.push_back(std::move(f));
                    }
                    return out;
                }
            }
        }
        int batch = round == 0 ? 1 : (int)std::max<long>(threads, ((long)(0.15 * (double)used) + threads - 1) / threads * threads);
        std::vector<uint32_t> ps(batch);
        for (auto& pp : ps) pp = take_prime();
        std::vector<std::optional<Values>> res(batch);
        std::vector<PolyRows> rows(batch);
        std::vector<char> sparse_ok(batch, 0);
        std::vector<size_t> learned_needs;
        std::atomic<int> next_k{0};
        // The first prime finds the degrees (its points on all threads); later primes, one per
        // thread, use exactly the points they need. Each converts its result to numerators.
        int inner = batch == 1 ? threads : 1;
        parallel_for(std::min(threads, batch), [&](int) {
            for (int q; (q = next_k.fetch_add(1)) < batch;) {
                std::mt19937_64 r2(0xabcdef ^ ps[q]);
                std::vector<uint32_t> point(k, 0);
                if (k >= 3 && support.empty()) {  // the first prime: Zippel's learning
                    auto lr = learn_rows(L, in, ps[q], k, {}, max_points, r2, inner);
                    if (lr) {
                        rows[q] = std::move(lr->rows);
                        learned_needs = std::move(lr->needs);
                        sparse_ok[q] = 1;
                    }
                    continue;
                }
                if (k >= 3 && !plan.ok) continue;  // no sparse plan: the generic engine is cheaper than dense
                if (plan.ok) {  // supports known: sparse in t_1..t_{k-1}
                    auto sp = sparse_prime(L, in, ps[q], k, plan, needs, max_points, r2);
                    if (sp) {
                        rows[q] = std::move(*sp);
                        sparse_ok[q] = 1;
                        continue;
                    }
                    if (k >= 3) continue;  // an unlucky prime (a dense run would cost far more)
                }
                std::vector<size_t> hint = needs.empty() ? std::vector<size_t>(k + 1, 0) : needs;
                res[q] = rec(L, in, ps[q], k, point, r2, max_points, hint, !needs.empty(), inner);
                if (res[q]) rows[q] = numerators(*res[q], k, ps[q]);
            }
        });
        used += batch;
        std::vector<Aligned> imgs;
        std::vector<uint32_t> ips;
        for (int q = 0; q < batch; ++q) {
            if (!res[q] && !sparse_ok[q]) { ++bad; continue; }
            auto sh = res[q] ? shape(*res[q]) : layout;
            if (layout.empty()) {
                if (res[q]) {
                    layout = sh;
                    needs.assign(k + 1, 0);
                    for (auto& el : *res[q])
                        for (auto& nd : el) level_needs(nd, 1, k, needs);
                    for (int l = 1; l <= k; ++l) needs[l] += 1;  // a margin against an unlucky first prime
                } else {  // learned sparsely: no dense shape
                    layout = sh = {SIZE_MAX};
                    needs = learned_needs;
                    needs.resize(k + 1, 0);
                }
                support.clear();
                for (auto& row : rows[q]) {
                    support.emplace_back();
                    for (auto& [e, c] : row) support.back().push_back(e);
                }
                plan = make_plan(support, L.exps, k, rows[q], ps[q]);
            }
            if (sh != layout || rows[q].size() != support.size()) { ++bad; continue; }
            Aligned v(support.size());
            bool fits = true;
            for (size_t r = 0; r < support.size() && fits; ++r) {
                v[r].assign(support[r].size(), 0);
                size_t at = 0;
                for (auto& [e, c] : rows[q][r]) {  // both sorted by exponents
                    while (at < support[r].size() && support[r][at] < e) ++at;
                    if (at == support[r].size() || support[r][at] != e) { fits = false; break; }
                    v[r][at] = c;
                }
            }
            if (!fits) { ++bad; continue; }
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
