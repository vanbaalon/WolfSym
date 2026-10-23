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
    long digits = 0;
};

// Evaluates a closed expression (no free symbols) to `digits` significant
// digits, raising the working precision until the ball is accurate enough.
// Throws UnsupportedDomainError for free symbols or functions without a
// numerical implementation, NumericalPrecisionError if accuracy is not reached.
BallResult evaluate_arb(const Expr& e, long digits);

// The ball itself, with relative accuracy of at least `digits` decimal digits
// (or a ball around zero of radius below 10^-digits).
void evaluate_acb(acb_t out, const Expr& e, long digits);

}  // namespace wolfsymb
