// Numerical evaluation in FLINT ball arithmetic (catalogue 089, V1 §5.8).
// Never used to decide exact equality; results carry an error radius.
#pragma once

#include <string>

#include <flint/acb.h>

#include "expr/expr.hpp"

namespace wolfsymb {

struct BallResult {
    std::string real;  // midpoints with the requested number of digits
    std::string imag;
    double real_d = 0, imag_d = 0;
    double radius = 0;  // max of the real and imaginary radii (as a double)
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
