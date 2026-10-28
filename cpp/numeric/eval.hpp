// Numerical evaluation in FLINT ball arithmetic (catalogue 089, V1 §5.8).
// Never used to decide exact equality; results carry an error radius.
#pragma once

#include <cmath>
#include <string>
#include <vector>

#include <flint/acb.h>

#include "expr/expr.hpp"

namespace wolfsymb {

struct BallResult {
    std::string real;  // midpoints with the requested number of digits
    std::string imag;
    double real_d = 0, imag_d = 0;
    double radius = 0;  // max of the real and imaginary radii (as a double: an upper bound, saturating at 2^-1000
                        // for tiny radii and inf beyond the double range)
    std::string radius_exact;  // the same radius exactly, "m e" = m * 2^e (decimal integers; "0 0"; "inf")
    // False when a truncation error was only estimated, not bounded (eta words
    // of depth >= 2 use the last term of an asymptotic series): the ball is then
    // strong evidence, not a certified enclosure.
    bool certified = true;
    long digits = 0;
};

// Evaluates a closed expression (no free symbols) to `digits` significant
// digits, raising the working precision until the ball is accurate enough.
// Throws UnsupportedDomainError for free symbols or functions without a
// numerical implementation, NumericalPrecisionError if accuracy is not reached.
BallResult evaluate_arb(const Expr& e, long digits);
// evaluate_arb without the decimal strings: the same real_d, imag_d, radius and certified (and the same exceptions),
// for callers that only compare doubles (cpp/zerotest point tests).
struct BallDoubles {
    double real_d = 0, imag_d = 0, radius = 0;
    bool certified = true;
};
BallDoubles evaluate_arb_doubles(const Expr& e, long digits);

// Certified definite integral of f over the segment [a, b] in the complex plane (closed endpoints, a
// straight path), by Arb's adaptive Gauss-Legendre integrator with certified holomorphy checks:
// accurate = the enclosure reaches `digits` digits; converged = the integrator met its goal. Endpoint
// singularities and infinite intervals are handled by the caller (substitutions).
struct IntegralResult {
    BallResult ball;
    bool accurate = false;
    bool converged = false;
};
IntegralResult integrate_arb(const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits);
// Double-exponential estimates (not certified; the radius is the difference of the last two levels):
// tanh-sinh on [a, b], exp-sinh on [a, oo). They never evaluate f at an endpoint, so logarithmic and
// removable endpoint singularities and exponentially decaying tails are fine.
IntegralResult integrate_de(const Expr& f, const Expr& x, const Expr& a, const Expr& b, long digits);
IntegralResult integrate_de_infinite(const Expr& f, const Expr& x, const Expr& a, long digits);

// Batch evaluation (GFX-CORE-005): the outputs at each point, a point giving values (closed
// expressions, usually numbers) to the input symbols. One evaluator per point and precision serves
// all outputs, so shared subexpressions are evaluated once; the precision is raised per point for
// the outputs not yet accurate. Each output of each point gets its own status, so one pole does not
// discard the batch. A deadline or interrupt (check_deadline, between points and inside the
// evaluation) leaves the remaining entries Cancelled instead of throwing.
enum class BatchStatus : int { Finite = 0, DomainInvalid = 1, Nonfinite = 2, Unsupported = 3, PrecisionExhausted = 4,
                               Cancelled = 5 };
struct BatchValue {
    BallResult ball;  // set for Finite and PrecisionExhausted (then the midpoint is not accurate)
    BatchStatus status = BatchStatus::Cancelled;
    std::string message;
};
// Box evaluation (GFX-CORE-007): an enclosure of each output over a whole box of inputs (each input a
// real interval or a complex rectangle [re_lo, re_hi] + i [im_lo, im_hi], exact rational bounds), by
// the natural interval extension at `prec` bits: piecewise gives the hull of the branches that may be
// chosen, jumps the hull of their values. Bounds are outward-rounded doubles. Status: Certified (a
// finite enclosure), Unknown (no finite enclosure: a pole, singular or undefined point, or a cut of
// a real-only function, may lie in the box), Unresolved (time limit or interrupt), Unsupported,
// DomainInvalid (no value anywhere in the box). `dependency` per output: an input occurs more than
// once, so the enclosure may be wider than the true range (x (1 - x) on [0, 1] gives [0, 1]).
enum class BoxStatus : int { Certified = 0, Unknown = 1, Unresolved = 2, Unsupported = 3, DomainInvalid = 4 };
struct BoxValue {
    double re_lo = -INFINITY, re_hi = INFINITY, im_lo = -INFINITY, im_hi = INFINITY;
    BoxStatus status = BoxStatus::Unresolved;
    std::string message;
};
struct BoxResult {
    std::vector<std::vector<BoxValue>> values;  // [box][output]
    std::vector<bool> dependency;               // [output]
};
BoxResult evaluate_box(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                       const std::vector<std::vector<std::vector<Expr>>>& boxes, long prec);

std::vector<std::vector<BatchValue>> evaluate_batch(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                                                    const std::vector<std::vector<Expr>>& points, long digits);

// The ball itself, with relative accuracy of at least `digits` decimal digits
// (or a ball around zero of radius below 10^-digits).
void evaluate_acb(acb_t out, const Expr& e, long digits);
// One evaluation at working precision `prec` bits (no precision loop).
void evaluate_acb_at(const Expr& e, acb_t out, slong prec);
// The printed form of a ball; ball_accurate: `want` bits of relative accuracy,
// or a ball around zero of radius below 2^-want.
BallResult ball_result(const acb_t z, long digits);
// Truth of a closed predicate (lt, le, eq, ne, not, and, or, true, false) by certified balls: 1 true,
// 0 false, -1 not decided up to about 32 times `digits` digits (equal values, or a value on a boundary).
int truth_arb(const Expr& e, long digits);
bool ball_accurate(const acb_t z, slong want);

}  // namespace wolfsymb
