// Internal entry points of the series engine shared by series.cpp and limits.cpp (not a
// public header).
#pragma once

#include <string>

#include "expr/expr.hpp"

namespace wolfsymb::series_detail {

// The leading term of e at the point: index v (exponent v/den of t), its coefficient c (may
// contain L, the symbol for log t) and the non-analytic prefactor.
struct Leading {
    long den = 1;
    long v = 0;
    Expr c;
    Expr pre;
    Expr L;
};
Leading leading_term(const Expr& e, const Expr& var, const Expr& point, bool inf);

void check_args(const Expr& e, const Expr& var, const Expr& point, bool inf);
// False for a closed constant of built-in functions without a finite value (log(0), atan(I), tan(pi/2), Gamma(0)).
bool closed_constant_finite(const Expr& e);
Expr fresh_symbol(Context* ctx, const Expr& e, const std::string& base);

}  // namespace wolfsymb::series_detail
