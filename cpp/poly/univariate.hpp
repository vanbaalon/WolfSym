// Internal: conversions between the one-variable slice of poly_detail::Space and FLINT's fmpq_poly, used by the
// univariate fast paths (division, resultant, interpolation, decomposition).
#pragma once

#include <flint/fmpq_poly.h>

#include <vector>

#include "poly/rational.hpp"

namespace wolfsymb::poly_detail {

// The polynomial p of Space s (generator 0 is the variable, no other generators, no I) as an fmpq_poly.
inline void to_fmpq_poly(fmpq_poly_t out, const MP& p, const Space& s) {
    fmpq_poly_zero(out);
    std::vector<ulong> e(s.nv());
    fmpq_t c;
    fmpq_init(c);
    for (slong t = 0; t < p.length(); ++t) {
        fmpq_mpoly_get_term_coeff_fmpq(c, p.get(), t, s.ctx());
        fmpq_mpoly_get_term_exp_ui(e.data(), p.get(), t, s.ctx());
        fmpq_poly_set_coeff_fmpq(out, (slong)e[0], c);
    }
    fmpq_clear(c);
}

inline Expr from_fmpq_poly(const Space& s, const fmpq_poly_t q) {
    MP out(s.ctx());
    std::vector<ulong> e(s.nv(), 0);
    fmpq_t c;
    fmpq_init(c);
    for (slong k = fmpq_poly_degree(q); k >= 0; --k) {
        fmpq_poly_get_coeff_fmpq(c, q, k);
        if (fmpq_is_zero(c)) continue;
        e[0] = (ulong)k;
        fmpq_mpoly_push_term_fmpq_ui(out.get(), c, e.data(), s.ctx());
    }
    fmpq_clear(c);
    fmpq_mpoly_sort_terms(out.get(), s.ctx());
    fmpq_mpoly_combine_like_terms(out.get(), s.ctx());
    return s.to_expr(out);
}

// gcd of two polynomials of Space s: Brown's algorithm for small inputs in few variables (several times faster than
// FLINT's default heuristic there; Zippel first for several variables), the default otherwise. False when FLINT fails.
inline bool gcd_fast(MP& g, const MP& a, const MP& b, const Space& s) {
    if (s.nv() <= 4 && a.length() <= 400 && b.length() <= 400) {
        bool low = true;
        for (slong v = 0; v < s.nv() && low; ++v)
            low = fmpq_mpoly_degree_si(a.get(), v, s.ctx()) <= 64 && fmpq_mpoly_degree_si(b.get(), v, s.ctx()) <= 64;
        // Zippel's sparse interpolation beats Brown by ~1.6x for sparse inputs in 2-4 variables (it reports failure
        // rather than returning a wrong answer, and Brown then takes over).
        if (low && s.nv() >= 2 && fmpq_mpoly_gcd_zippel(g.get(), a.get(), b.get(), s.ctx())) return true;
        if (low && fmpq_mpoly_gcd_brown(g.get(), a.get(), b.get(), s.ctx())) return true;
    }
    return fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s.ctx()) != 0;
}

// Factors that occur (identically) in both products a = c*f1*..., b = c'*g1*...: the common product and the two
// remainders, so that gcd(a, b) = common * gcd(ra, rb) and lcm(a, b) = common * lcm(ra, rb). False when there is none.
inline bool split_common_factors(const Expr& a, const Expr& b, Expr& common, Expr& ra, Expr& rb) {
    if (a.kind() != Kind::Mul || b.kind() != Kind::Mul) return false;
    const auto& fa = as<MulNode>(a).factors;
    const auto& fb = as<MulNode>(b).factors;
    ExprSet inb(fb.begin(), fb.end());
    std::vector<Expr> com, restA, restB;
    ExprSet taken;
    for (const Expr& f : fa) {
        if (inb.count(f) && f.kind() != Kind::Number) {
            com.push_back(f);
            taken.insert(f);
        } else {
            restA.push_back(f);
        }
    }
    if (com.empty()) return false;
    for (const Expr& f : fb)
        if (!taken.count(f)) restB.push_back(f);
    Context* ctx = a.ctx();
    restA.push_back(number(ctx, as<MulNode>(a).coeff));
    restB.push_back(number(ctx, as<MulNode>(b).coeff));
    common = mul(ctx, com);
    ra = mul(ctx, restA);
    rb = mul(ctx, restB);
    return true;
}

// Divides by the leading coefficient (FLINT's gcd convention).
inline void make_monic(MP& g, const Space& s) {
    if (g.is_zero()) return;
    fmpq_t lc;
    fmpq_init(lc);
    fmpq_mpoly_get_term_coeff_fmpq(lc, g.get(), 0, s.ctx());
    fmpq_mpoly_scalar_div_fmpq(g.get(), g.get(), lc, s.ctx());
    fmpq_clear(lc);
}

// The polynomial e of Space s as one MP; false unless it is a nonzero polynomial over Q.
inline bool to_poly_q(const Space& s, RationalConverter& conv, const Expr& e, MP& out) {
    RF r = conv.canonicalize(conv.convert(e));
    if (!r.d.is_one() || s.has_I(r.n) || r.n.is_zero()) return false;
    out = std::move(r.n);
    return true;
}

}  // namespace wolfsymb::poly_detail
