// Trigonometric reduction and exponential-to-trigonometric conversion (the fast paths of
// wolfsymb.trig): exact Fourier coefficients on integer frequency vectors.
#pragma once

#include "expr/expr.hpp"

namespace wolfsymb {

// Products and powers of sin and cos of Q-linear arguments (other factors free of
// trigonometric functions) as sums of sin and cos of multiple angles; a null Expr when the
// expression has another shape (the caller falls back to the general method).
Expr trig_reduce_fourier(const Expr& e);

// Terms c * exp(i phi) (phi real-linear in its atoms) paired into cos and sin:
// c+ e^{i phi} + c- e^{-i phi} = (c+ + c-) cos(phi) + i (c+ - c-) sin(phi), phi oriented so that
// its first atom (canonical order) has a positive coefficient. Other terms are kept.
Expr exp_to_trig(const Expr& e);

}  // namespace wolfsymb
