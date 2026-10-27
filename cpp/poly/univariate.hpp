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
// FLINT's default heuristic there), the default otherwise. False when FLINT fails.
inline bool gcd_fast(MP& g, const MP& a, const MP& b, const Space& s) {
    if (s.nv() <= 4 && a.length() <= 400 && b.length() <= 400) {
        bool low = true;
        for (slong v = 0; v < s.nv() && low; ++v)
            low = fmpq_mpoly_degree_si(a.get(), v, s.ctx()) <= 64 && fmpq_mpoly_degree_si(b.get(), v, s.ctx()) <= 64;
        if (low && fmpq_mpoly_gcd_brown(g.get(), a.get(), b.get(), s.ctx())) return true;
    }
    return fmpq_mpoly_gcd(g.get(), a.get(), b.get(), s.ctx()) != 0;
}

}  // namespace wolfsymb::poly_detail
