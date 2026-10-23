#include "poly/gaussian.hpp"

#include "core/scope_exit.hpp"

#include <algorithm>
#include <map>

#include <flint/fmpq_mpoly_factor.h>
#include <flint/nmod_mpoly.h>
#include <flint/ulong_extras.h>

namespace wolfsymb::poly_detail {

namespace {

using Exps = std::vector<ulong>;

// Leading Gaussian coefficient (the first run of terms that differ only in I).
Num leading_coefficient(const Space& s, const MP& p) {
    slong nv = s.nv(), iv = s.iv();
    Exps e0(nv), e(nv);
    fmpq_t c, zero;
    fmpq_init(c);
    fmpq_init(zero);
    Num out(0);
    fmpq_mpoly_get_term_exp_ui(e0.data(), p.get(), 0, s.ctx());
    for (slong t = 0; t < p.length(); ++t) {
        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s.ctx());
        if (!std::equal(e.begin(), e.begin() + iv, e0.begin())) break;
        fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, s.ctx());
        out = out + (e[iv] ? Num(zero, c) : Num(c, zero));
    }
    fmpq_clear(c);
    fmpq_clear(zero);
    return out;
}

MP monic(const Space& s, const MP& p) {
    if (p.is_zero()) return p;
    Num lc = leading_coefficient(s, p);
    if (lc.is_one()) return p;
    return s.reduce(p * s.constant(Num(1) / lc));
}

bool is_constant(const Space& s, const MP& p) {
    for (slong v = 0; v < s.iv(); ++v)
        if (fmpq_mpoly_degree_si(p.get(), v, s.ctx()) > 0) return false;
    return true;
}

// Image of p (integer polynomial under its content) in F_p[gens] with i -> r.
void image(nmod_mpoly_t out, const Space& s, const MP& p, ulong r, const nmod_mpoly_ctx_t ctx) {
    const fmpz_mpoly_struct* z = p.get()->zpoly;
    const fmpz_mpoly_ctx_struct* zc = s.ctx()->zctx;
    slong nv = s.nv(), iv = s.iv();
    Exps e(nv);
    nmod_mpoly_zero(out, ctx);
    fmpz_t c;
    fmpz_init(c);
    ulong m = ctx->mod.n;
    for (slong t = 0; t < fmpz_mpoly_length(z, zc); ++t) {
        fmpz_mpoly_get_term_coeff_fmpz(c, z, t, zc);
        fmpz_mpoly_get_term_exp_ui(e.data(), z, t, zc);
        ulong v = fmpz_fdiv_ui(c, m);
        if (e[iv] & 1) v = n_mulmod2_preinv(v, r, m, ctx->mod.ninv);
        if (e[iv] & 2) v = v ? m - v : 0;
        if (v) nmod_mpoly_push_term_ui_ui(out, v, e.data(), ctx);  // first iv entries used
    }
    fmpz_clear(c);
    nmod_mpoly_sort_terms(out, ctx);
    nmod_mpoly_combine_like_terms(out, ctx);
}

int compare_exps(const Exps& a, const Exps& b) {
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}

// Leading monomial (generators only) of an integer image.
Exps lead_exps(const nmod_mpoly_t p, slong n, const nmod_mpoly_ctx_t ctx) {
    Exps e(n);
    nmod_mpoly_get_term_exp_ui(e.data(), p, 0, ctx);
    return e;
}

}  // namespace

bool divides_gaussian(const Space& s, MP& q, const MP& a, const MP& b) {
    if (b.is_zero()) return false;
    if (!s.has_I(b)) return fmpq_mpoly_divides(q.get(), a.get(), b.get(), s.ctx());
    MP c = s.conj(b);
    MP num = s.reduce(a * c), den = s.reduce(b * c);
    if (!fmpq_mpoly_divides(q.get(), num.get(), den.get(), s.ctx())) return false;
    q = s.reduce(q);
    return true;
}

MP gcd_gaussian(const Space& s, const MP& a, const MP& b) {
    if (a.is_zero()) return monic(s, b);
    if (b.is_zero()) return monic(s, a);
    if (is_constant(s, a) || is_constant(s, b)) return s.one();
    slong ng = s.iv();  // generators without I
    // Leading generator monomials of the inputs: a prime that loses them is skipped.
    auto lead_of = [&](const MP& p) {
        Exps e(s.nv());
        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), 0, s.ctx());
        e.resize(ng);
        return e;
    };
    Exps la = lead_of(a), lb = lead_of(b);
    std::vector<std::pair<Exps, std::pair<fmpz*, fmpz*>>> acc;  // monomial -> (re, im) mod M
    Exps best;
    bool have = false;
    fmpz_t M;
    fmpz_init_set_ui(M, 1);
    auto clear_acc = [&]() {
        for (auto& [m, ab] : acc) {
            fmpz_clear(ab.first);
            fmpz_clear(ab.second);
            delete ab.first;
            delete ab.second;
        }
        acc.clear();
    };
    ulong p = (UWORD(1) << 62) - 1;
    MP result(s.ctx());
    bool done = false;
    for (int round = 0; round < 400 && !done; ++round) {
        check_deadline();
        do { p = n_nextprime(p, 1); } while (p % 4 != 1);
        ulong r = n_sqrtmod(p - 1, p);
        nmod_mpoly_ctx_t ctx;
        nmod_mpoly_ctx_init(ctx, ng, ORD_LEX, p);
        nmod_mpoly_t Ap, Bp, Am, Bm, Gp, Gm;
        for (auto* x : {Ap, Bp, Am, Bm, Gp, Gm}) nmod_mpoly_init(x, ctx);
        auto cleanup = [&]() {
            for (auto* x : {Ap, Bp, Am, Bm, Gp, Gm}) nmod_mpoly_clear(x, ctx);
            nmod_mpoly_ctx_clear(ctx);
        };
        image(Ap, s, a, r, ctx);
        image(Bp, s, b, r, ctx);
        image(Am, s, a, p - r, ctx);
        image(Bm, s, b, p - r, ctx);
        bool bad = nmod_mpoly_is_zero(Ap, ctx) || nmod_mpoly_is_zero(Bp, ctx) || nmod_mpoly_is_zero(Am, ctx) ||
                   nmod_mpoly_is_zero(Bm, ctx);
        if (!bad) bad = lead_exps(Ap, ng, ctx) != la || lead_exps(Am, ng, ctx) != la || lead_exps(Bp, ng, ctx) != lb ||
                        lead_exps(Bm, ng, ctx) != lb;
        if (!bad) bad = !nmod_mpoly_gcd(Gp, Ap, Bp, ctx) || !nmod_mpoly_gcd(Gm, Am, Bm, ctx);
        if (!bad) bad = nmod_mpoly_length(Gp, ctx) != nmod_mpoly_length(Gm, ctx);
        // The two images must have the same support.
        std::vector<Exps> mons;
        if (!bad) {
            for (slong t = 0; t < nmod_mpoly_length(Gp, ctx) && !bad; ++t) {
                Exps e1(ng), e2(ng);
                nmod_mpoly_get_term_exp_ui(e1.data(), Gp, t, ctx);
                nmod_mpoly_get_term_exp_ui(e2.data(), Gm, t, ctx);
                if (e1 != e2) bad = true;
                mons.push_back(e1);
            }
        }
        if (bad) {
            cleanup();
            continue;
        }
        if (mons.size() == 1 && std::all_of(mons[0].begin(), mons[0].end(), [](ulong v) { return v == 0; })) {
            // Coprime modulo p (and the true gcd can only be smaller): gcd 1
            // unless p is unlucky; accept after a check that 1 is consistent
            // with the leading monomials, which it always is.
            cleanup();
            clear_acc();
            fmpz_clear(M);
            return s.one();
        }
        Exps lm = mons[0];
        if (have) {
            int c = compare_exps(lm, best);
            if (c > 0) {  // unlucky prime
                cleanup();
                continue;
            }
            if (c < 0 || mons.size() != acc.size()) {  // earlier primes were unlucky
                clear_acc();
                fmpz_one(M);
                have = false;
            } else {
                for (size_t i = 0; i < mons.size(); ++i)
                    if (mons[i] != acc[i].first) { bad = true; break; }
                if (bad) {
                    clear_acc();
                    fmpz_one(M);
                    have = false;
                }
            }
        }
        // Gaussian coefficients modulo p: re = (c+ + c-)/2, im = (c+ - c-)/(2r).
        ulong inv2 = n_invmod(2, p), inv2r = n_invmod(n_mulmod2_preinv(2, r, p, ctx->mod.ninv), p);
        if (!have) {
            for (auto& m : mons) acc.push_back({m, {new fmpz, new fmpz}}), fmpz_init(acc.back().second.first),
                                                                           fmpz_init(acc.back().second.second);
            best = lm;
            have = true;
        }
        fmpz_t res, newM;
        fmpz_init(res);
        fmpz_init(newM);
        fmpz_mul_ui(newM, M, p);
        for (size_t i = 0; i < mons.size(); ++i) {
            ulong cp = nmod_mpoly_get_term_coeff_ui(Gp, (slong)i, ctx), cm = nmod_mpoly_get_term_coeff_ui(Gm, (slong)i, ctx);
            ulong re = n_mulmod2_preinv(n_addmod(cp, cm, p), inv2, p, ctx->mod.ninv);
            ulong im = n_mulmod2_preinv(n_submod(cp, cm, p), inv2r, p, ctx->mod.ninv);
            fmpz_CRT_ui(acc[i].second.first, acc[i].second.first, M, re, p, 0);
            fmpz_CRT_ui(acc[i].second.second, acc[i].second.second, M, im, p, 0);
        }
        fmpz_set(M, newM);
        fmpz_clear(res);
        fmpz_clear(newM);
        cleanup();
        // Rational reconstruction and trial division.
        bool ok = true;
        MP cand(s.ctx());
        {
            TermSink sink(s.ctx());
            fmpq_t q;
            fmpq_init(q);
            Exps e(s.nv());
            for (size_t i = 0; i < acc.size() && ok; ++i) {
                std::copy(acc[i].first.begin(), acc[i].first.end(), e.begin());
                for (int part = 0; part < 2 && ok; ++part) {
                    if (!fmpq_reconstruct_fmpz(q, part ? acc[i].second.second : acc[i].second.first, M)) {
                        ok = false;
                        break;
                    }
                    e[s.iv()] = (ulong)part;
                    sink.add(q, e.data());
                }
            }
            fmpq_clear(q);
            if (ok) cand = sink.finish();
        }
        if (!ok) continue;
        MP qa(s.ctx()), qb(s.ctx());
        if (divides_gaussian(s, qa, a, cand) && divides_gaussian(s, qb, b, cand)) {
            result = monic(s, cand);
            done = true;
        }
    }
    clear_acc();
    fmpz_clear(M);
    if (!done) throw UnsupportedDomainError("gcd over Q(i): modular algorithm did not converge");
    return result;
}

namespace {

// p(x_v -> x_v + t*I).
MP shift(const Space& s, const MP& p, slong v, long t) {
    if (t == 0) return p;
    std::vector<MP> images;
    for (slong k = 0; k < s.nv(); ++k) images.push_back(s.gen(k));
    images[v] = images[v] + s.constant(Num(t) * Num::imaginary_unit());
    std::vector<const fmpq_mpoly_struct*> ptrs;
    for (const MP& m : images) ptrs.push_back(m.get());
    MP r(s.ctx());
    if (!fmpq_mpoly_compose_fmpq_mpoly(r.get(), p.get(), const_cast<fmpq_mpoly_struct* const*>(ptrs.data()), s.ctx(), s.ctx()))
        throw UnsupportedDomainError("factor over Q(i): substitution failed");
    return s.reduce(r);
}

// Coefficients of p as a polynomial in x_v.
std::vector<MP> coefficients_in(const Space& s, const MP& p, slong v) {
    std::map<ulong, TermSink*> parts;
    Exps e(s.nv());
    fmpq_t c;
    fmpq_init(c);
    for (slong t = 0; t < p.length(); ++t) {
        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s.ctx());
        fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, s.ctx());
        ulong k = e[v];
        e[v] = 0;
        auto it = parts.find(k);
        if (it == parts.end()) it = parts.emplace(k, new TermSink(s.ctx())).first;
        it->second->add(c, e.data());
    }
    fmpq_clear(c);
    std::vector<MP> out;
    for (auto& [k, sink] : parts) {
        out.push_back(sink->finish());
        delete sink;
    }
    return out;
}

void factor_rec(const Space& s, const MP& f, std::vector<std::pair<MP, long>>& out) {
    if (is_constant(s, f)) return;
    slong v = 0;
    while (v < s.iv() && fmpq_mpoly_degree_si(f.get(), v, s.ctx()) <= 0) ++v;
    // Content in x_v (a polynomial in the other generators) is factored recursively.
    MP content(s.ctx());
    for (const MP& c : coefficients_in(s, f, v)) {
        content = content.is_zero() ? monic(s, c) : gcd_gaussian(s, content, c);
        if (is_constant(s, content)) break;
    }
    MP prim = f;
    if (!is_constant(s, content)) {
        MP q(s.ctx());
        divides_gaussian(s, q, f, content);
        prim = q;
        factor_rec(s, content, out);
    }
    // Trager's method on the primitive part.
    for (long t : {0L, 1L, -1L, 2L, -2L, 3L, -3L, 5L, -5L, 7L, 11L, 13L}) {
        check_deadline();
        MP ps = shift(s, prim, v, -t);
        MP N = s.reduce(ps * s.conj(ps));  // the norm, real
        fmpq_mpoly_factor_t fac;
        fmpq_mpoly_factor_init(fac, s.ctx());
        auto clear_fac = scope_exit([&] { fmpq_mpoly_factor_clear(fac, s.ctx()); });  // also on a deadline in gcd_gaussian
        if (!fmpq_mpoly_factor(fac, N.get(), s.ctx()))
            throw UnsupportedDomainError("factor over Q(i): factorisation of the norm failed");
        bool ok = true;
        std::vector<std::pair<MP, long>> found;
        MP rem = ps;
        for (slong i = 0; i < fac->num && ok; ++i) {
            MP Nk(s.ctx());
            fmpq_mpoly_set(Nk.get(), fac->poly + i, s.ctx());
            MP h = gcd_gaussian(s, rem, Nk);
            if (is_constant(s, h)) { ok = false; break; }
            // Certificate: the norm of h is (a multiple of) the irreducible Nk.
            MP nh = s.reduce(h * s.conj(h)), q(s.ctx());
            if (!fmpq_mpoly_divides(q.get(), nh.get(), Nk.get(), s.ctx()) || !is_constant(s, q)) { ok = false; break; }
            long m = 0;
            MP quo(s.ctx());
            while (divides_gaussian(s, quo, rem, h)) {
                rem = quo;
                ++m;
            }
            if (m == 0) { ok = false; break; }
            found.push_back({h, m});
        }
        if (!ok || !is_constant(s, rem)) continue;
        for (auto& [h, m] : found) out.push_back({monic(s, shift(s, h, v, t)), m});
        return;
    }
    throw UnsupportedDomainError("factor over Q(i): no suitable shift found");
}

}  // namespace

std::vector<std::pair<MP, long>> factor_gaussian(const Space& s, const MP& f, Num& unit) {
    std::vector<std::pair<MP, long>> out;
    if (f.is_zero()) {
        unit = Num(0);
        return out;
    }
    unit = leading_coefficient(s, f);
    factor_rec(s, monic(s, f), out);
    // Merge equal factors (content and primitive parts may repeat).
    std::vector<std::pair<MP, long>> merged;
    for (auto& [h, m] : out) {
        bool hit = false;
        for (auto& [g, k] : merged)
            if (fmpq_mpoly_equal(g.get(), h.get(), s.ctx())) { k += m; hit = true; break; }
        if (!hit) merged.push_back({h, m});
    }
    return merged;
}

}  // namespace wolfsymb::poly_detail
