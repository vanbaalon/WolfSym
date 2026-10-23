// Series expansions, asymptotics and limits (V1 §5.3).
//
// A series of f at x = a (or x -> +infinity) is
//     prefactor * sum_k c_k t^(k/den) + O(t^(end/den)),
// with t = x - a (t = 1/x at infinity), exact coefficients c_k that may
// contain parameters and log(t), and an optional non-analytic prefactor such
// as x^alpha or exp(1/x). Coefficients are computed lazily: when terms cancel,
// the engine computes further terms instead of restarting.
#pragma once

#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct SeriesResult {
    Expr var;
    Expr point;               // the finite expansion point (unused at infinity)
    bool at_infinity = false; // x -> +infinity, t = 1/x
    long den = 1;             // exponents are k/den
    Expr prefactor;           // 1 when there is none
    long start = 0;           // index of coeffs[0]
    long end = 0;             // remainder O(t^(end/den)); coefficients known for indices < end
    std::vector<Expr> coeffs; // canonical coefficients for indices start .. end-1

    Expr t_expr() const;                   // x - a, or 1/x
    Expr term_power(long index) const;     // t^(index/den) in terms of x
    Expr truncate() const;                 // the series without its remainder
    Expr coefficient(const Num& exponent) const;
    long valuation() const;                // first index with a nonzero coefficient (end if none)
};

// Expansion through exponent `order` (Mathematica's Series[f, {x, a, n}]
// meaning: terms with exponent <= order; for a prefactor, of the series part).
SeriesResult series(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order);

// The first `count` nonzero terms, however far they are (lazy search).
SeriesResult series_terms(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, long count);

// Arithmetic on truncated series at the same point (orders tracked).
SeriesResult series_add(const SeriesResult& a, const SeriesResult& b);
SeriesResult series_neg(const SeriesResult& a);
SeriesResult series_mul(const SeriesResult& a, const SeriesResult& b);
SeriesResult series_inv(const SeriesResult& a);
SeriesResult series_pow(const SeriesResult& a, long k);
SeriesResult series_diff(const SeriesResult& a);  // d/dx
SeriesResult series_from_expr_like(const Expr& e, const SeriesResult& like);

enum class LimitKind { Finite, PlusInfinity, MinusInfinity, ComplexInfinity, Indeterminate, Unknown };

struct LimitResult {
    LimitKind kind = LimitKind::Unknown;
    Expr value;  // for Finite
};

// infinity: 0 for a finite point, +1 for x -> +oo, -1 for x -> -oo.
// direction (finite points): 0 two-sided, +1 from above, -1 from below.
LimitResult limit(const Expr& e, const Expr& var, const Expr& point, int infinity, int direction);

}  // namespace wolfsymb
