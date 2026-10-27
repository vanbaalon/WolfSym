#include "poly/factor_q.hpp"

#include <flint/fmpq_mpoly_factor.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include <optional>

namespace wolfsymb::poly_detail {

namespace {

// Divides f by its content with the sign of its leading coefficient (term 0, the LEX-leading term) and returns
// that signed content.
Num normalise_factor(MP& f, const Space& s) {
    fmpq_t cnt, lc;
    fmpq_init(cnt);
    fmpq_init(lc);
    fmpq_mpoly_content(cnt, f.get(), s.ctx());
    fmpq_mpoly_get_term_coeff_fmpq(lc, f.get(), 0, s.ctx());
    if (fmpq_sgn(lc) < 0) fmpq_neg(cnt, cnt);
    fmpq_mpoly_scalar_div_fmpq(f.get(), f.get(), cnt, s.ctx());
    Num c(cnt, Num(0).im());
    fmpq_clear(cnt);
    fmpq_clear(lc);
    return c;
}

bool factor_mpoly(const Space& s, const MP& p, Num& constant, std::vector<std::pair<MP, long>>& out) {
    fmpq_mpoly_factor_t f;
    fmpq_mpoly_factor_init(f, s.ctx());
    if (!fmpq_mpoly_factor(f, p.get(), s.ctx())) {
        fmpq_mpoly_factor_clear(f, s.ctx());
        return false;
    }
    fmpq_mpoly_factor_make_integral(f, s.ctx());
    constant = Num(f->constant, Num(0).im());
    for (slong i = 0; i < f->num; ++i) {
        MP base(s.ctx());
        fmpq_mpoly_set(base.get(), f->poly + i, s.ctx());
        long k = fmpz_get_si(f->exp + i);
        constant = constant * normalise_factor(base, s).pow_si(k);
        out.emplace_back(std::move(base), k);
    }
    fmpq_mpoly_factor_clear(f, s.ctx());
    return true;
}

// q (nonzero, in exactly one variable v) over Z through fmpz_poly_factor; appends the factors and multiplies
// constant by q's unit part.
void factor_univariate(const Space& s, const MP& q, slong v, Num& constant, std::vector<std::pair<MP, long>>& out) {
    const fmpz_mpoly_struct* zq = q.get()->zpoly;
    const fmpz_mpoly_ctx_struct* zc = s.ctx()->zctx;
    fmpz_poly_t P;
    fmpz_poly_init(P);
    fmpz_t c;
    fmpz_init(c);
    for (slong t = 0; t < fmpz_mpoly_length(zq, zc); ++t) {
        fmpz_mpoly_get_term_coeff_fmpz(c, zq, t, zc);
        fmpz_poly_set_coeff_fmpz(P, fmpz_mpoly_get_term_var_exp_si(zq, t, v, zc), c);
    }
    fmpz_poly_factor_t F;
    fmpz_poly_factor_init(F);
    fmpz_poly_factor(F, P);
    constant = constant * Num(q.get()->content, Num(0).im()) * Num(F->c);
    std::vector<ulong> e(s.nv(), 0);
    for (slong i = 0; i < F->num; ++i) {
        const fmpz_poly_struct* g = F->p + i;
        MP base(s.ctx());
        fmpz_mpoly_struct* zb = base.get()->zpoly;
        for (slong k = fmpz_poly_degree(g); k >= 0; --k) {   // descending degree: LEX order
            if (fmpz_is_zero(g->coeffs + k)) continue;
            e[v] = (ulong)k;
            fmpz_mpoly_push_term_fmpz_ui(zb, g->coeffs + k, e.data(), zc);
        }
        fmpz_one(fmpq_numref(base.get()->content));
        fmpz_one(fmpq_denref(base.get()->content));
        fmpq_mpoly_reduce(base.get(), s.ctx());
        long k = (long)F->exp[i];
        constant = constant * normalise_factor(base, s).pow_si(k);
        out.emplace_back(std::move(base), k);
    }
    fmpz_poly_factor_clear(F);
    fmpz_clear(c);
    fmpz_poly_clear(P);
}

// True when q (no monomial factor, at least two variables) is irreducible by a cheap test: q has degree 1 in some
// variable v, q = a v + b, and a and b have no common factor (a or b a constant, or gcd(a, b) = 1) -- over
// Q[other variables] a polynomial of degree 1 is irreducible exactly when it is primitive --, or q has degree 2 in
// some v, is primitive in v and its discriminant in v is not a square. False means "not decided".
bool linear_irreducible(const Space& s, const MP& q, const std::vector<slong>& degs) {
    const fmpz_mpoly_struct* zq = q.get()->zpoly;
    const fmpz_mpoly_ctx_struct* zc = s.ctx()->zctx;
    slong len = fmpz_mpoly_length(zq, zc);
    std::vector<ulong> e(s.nv());
    slong gcd_var = -1;
    for (slong v = 0; v < s.nv(); ++v) {
        if (degs[v] != 1) continue;
        // a is a constant when the only term with v^1 is v itself; b when the only term free of v is a constant.
        slong n1 = 0, n0 = 0;
        bool pure1 = false, pure0 = false;
        for (slong t = 0; t < len; ++t) {
            fmpz_mpoly_get_term_exp_ui(e.data(), zq, t, zc);
            ulong others = 0;
            for (slong i = 0; i < s.nv(); ++i)
                if (i != v) others |= e[i];
            if (e[v] == 1) { ++n1; pure1 = others == 0; }
            else { ++n0; pure0 = others == 0; }
        }
        if ((n1 == 1 && pure1) || (n0 == 1 && pure0)) return true;
        if (gcd_var < 0) gcd_var = v;
    }
    auto coeff = [&](MP& out, slong var, ulong k) { fmpq_mpoly_get_coeff_vars_ui(out.get(), q.get(), &var, &k, 1, s.ctx()); };
    if (gcd_var >= 0) {
        MP a(s.ctx()), b(s.ctx()), g(s.ctx());
        coeff(a, gcd_var, 1);
        coeff(b, gcd_var, 0);
        if (fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s.ctx()) && g.is_one()) return true;
    }
    // Degree 2 in v, q = a v^2 + b v + c primitive in v (a or c a constant, or gcd(a, b, c) = 1): q is reducible
    // exactly when both factors are linear in v, i.e. when b^2 - 4ac is a square (in Q(others), hence, being a
    // polynomial, in Q[others]).
    for (slong v = 0; v < s.nv(); ++v) {
        if (degs[v] != 2) continue;
        MP a(s.ctx()), b(s.ctx()), c(s.ctx());
        coeff(a, v, 2);
        coeff(b, v, 1);
        coeff(c, v, 0);
        if (!a.is_constant() && !c.is_constant()) {
            MP g(s.ctx());
            if (!fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s.ctx()) || !fmpq_mpoly_gcd(g.get(), g.get(), c.get(), s.ctx()) ||
                !g.is_one())
                continue;
        }
        MP four(s.ctx());
        fmpq_mpoly_set_si(four.get(), 4, s.ctx());
        MP disc = b * b - four * a * c;
        if (!fmpq_mpoly_is_square(disc.get(), s.ctx())) return true;
    }
    return false;
}

}  // namespace

bool factor_over_q(const Space& s, const MP& p, Num& constant, std::vector<std::pair<MP, long>>& out) {
    out.clear();
    if (p.is_zero() || p.is_constant() || s.has_I(p)) return factor_mpoly(s, p, constant, out);
    // p = M q with M the monomial gcd of the terms (coefficient 1): its variables are factors of their own.
    std::vector<slong> degs(s.nv());
    MP M(s.ctx());
    fmpq_mpoly_term_content(M.get(), p.get(), s.ctx());
    const MP* q = &p;
    std::optional<MP> rest;
    constant = Num(1);
    if (!M.is_one()) {
        rest.emplace(p.exact_div(M));
        q = &*rest;
        fmpq_mpoly_degrees_si(degs.data(), M.get(), s.ctx());
        for (slong v = 0; v < s.nv(); ++v)
            if (degs[v] > 0) out.emplace_back(s.gen(v), (long)degs[v]);
    }
    fmpq_mpoly_degrees_si(degs.data(), q->get(), s.ctx());
    slong nvars = 0, var = -1;
    for (slong v = 0; v < s.nv(); ++v)
        if (degs[v] > 0) { ++nvars; var = v; }
    if (nvars == 0) {   // a monomial
        fmpq_t c;
        fmpq_init(c);
        fmpq_mpoly_get_fmpq(c, q->get(), s.ctx());
        constant = Num(c, Num(0).im());
        fmpq_clear(c);
        return true;
    }
    if (nvars == 1) {
        factor_univariate(s, *q, var, constant, out);
        return true;
    }
    if (linear_irreducible(s, *q, degs)) {
        MP base = *q;
        constant = normalise_factor(base, s);
        out.emplace_back(std::move(base), 1);
        return true;
    }
    std::vector<std::pair<MP, long>> more;
    Num c;
    if (!factor_mpoly(s, *q, c, more)) return false;
    constant = c;
    for (auto& f : more) out.push_back(std::move(f));
    return true;
}

}  // namespace wolfsymb::poly_detail
