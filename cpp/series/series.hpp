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

// A sum whose terms have different non-analytic prefactors (series_parts
// expands such sums part by part).
class MixedPrefactorError : public UnsupportedDomainError {
public:
    using UnsupportedDomainError::UnsupportedDomainError;
};

// Side of approach for real expansions at a finite point a (thread-local, default +1):
// logarithmic terms are written log(x - a) for side +1 (the principal-branch expansion valid
// for x > a, the default) and log(a - x) for side -1 (valid for x < a, e.g. log(1 - x) at
// x -> 1 from below, real there). Set for a scope with SeriesSide.
class SeriesSide {
public:
    explicit SeriesSide(int side);
    ~SeriesSide();
    static int current();

private:
    int previous_;
};

// Expansion through exponent `order` (Mathematica's Series[f, {x, a, n}]
// meaning: terms with exponent <= order; for a prefactor, of the series part).
SeriesResult series(const Expr& e, const Expr& var, const Expr& point, bool at_infinity, const Num& order);

// Like series(), but a sum of terms with different non-analytic prefactors
// gives one series per prefactor (e.g. exp(1/x) * (...) + x^a * (...) + ...).
std::vector<SeriesResult> series_parts(const Expr& e, const Expr& var, const Expr& point, bool at_infinity,
                                       const Num& order);

// Expansion at x -> -infinity (series of f(-y) at +infinity mapped back; integer powers of 1/x only).
std::vector<SeriesResult> series_parts_minus_infinity(const Expr& e, const Expr& var, const Num& order);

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
// e expanded deep enough to multiply (or divide) `like` without losing its relative precision: a factor of
// valuation v needs terms through like.end - like.valuation() + v (Mathematica: Series[f] x^-2 x^2 keeps its order).
SeriesResult series_from_expr_for_product(const Expr& e, const SeriesResult& like);
// The inverse function's series (Mathematica's InverseSeries): for
// s = b0 + b1 (x - a) + ... with b1 != 0, the series of x as a function of
// `var` at b0, to the same relative order. Numeric coefficients use FLINT's
// fast reversion.
SeriesResult series_inverse(const SeriesResult& s, const Expr& var);

// Multivariate expansion truncated by weight (V1 §5.3): each variable gets a
// positive rational weight (expanded at a finite point, or at infinity where
// 1/x carries the weight), and the result keeps every term of total weight
// <= order, grouped by weight. For example g with weight 1/2 and 1/u with
// weight 1 counts g^2 like 1/u.
struct WeightedVar {
    Expr var;
    Expr point;  // unused at infinity
    bool at_infinity = false;
    Num weight;
};
struct GradedSeries {
    std::vector<std::pair<Num, Expr>> parts;  // (weight, homogeneous part), increasing weight
    Num order;                                // the remainder has weight > order
    Context* ctx = nullptr;
    Expr truncate() const;
};
GradedSeries series_weighted(const Expr& e, const std::vector<WeightedVar>& vars, const Num& order);

// DirectedInfinity: |f| -> oo in the direction `value` (a unit complex number),
// like Mathematica's DirectedInfinity[z].
enum class LimitKind { Finite, PlusInfinity, MinusInfinity, ComplexInfinity, Indeterminate, Unknown, DirectedInfinity };

struct LimitResult {
    LimitKind kind = LimitKind::Unknown;
    Expr value;  // for Finite; the direction for DirectedInfinity
};

// infinity: 0 for a finite point, +1 for x -> +oo, -1 for x -> -oo.
// direction (finite points): 0 two-sided, +1 from above, -1 from below.
LimitResult limit(const Expr& e, const Expr& var, const Expr& point, int infinity, int direction);

}  // namespace wolfsymb
