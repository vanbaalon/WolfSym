// Trigonometric identity decisions (port of trig.trig_identity, trig._exp_variables, trig.fourier_constant and
// trig._constant_value; core plan wave 10, W10-2). Same verdicts as the Python reference.
//
// trig_identity writes sin, cos, tan, sec, csc, cot, their hyperbolic forms and exp of Q(i)-linear arguments as rational
// functions of w_m = exp(m/L), z_m = exp(i m/L); a zero canonical form proves the identity, and constants cos(q pi)
// reduce modulo the cyclotomic polynomial Phi_2L(z) (Watkins and Zeitlin, Amer. Math. Monthly 100 (1993); Conway and
// Jones, Acta Arith. 30 (1976)). Polynomials in sin, cos of Q-linear arguments are decided by their Fourier form first
// (cpp/tools/trig.cpp).
#pragma once

#include "zerotest/common.hpp"

namespace wolfsymb::zt {

// True when d = 0 follows from the exponential forms, else None (never False).
Tri trig_identity(const Expr& d);

// trig.fourier_constant (without its per-call cache): kind 0 = None, 1 = the rational constant `value`,
// 2 = NOT_CONSTANT.
struct FourierConstant {
    int kind = 0;
    Expr value;
};
FourierConstant fourier_constant(const Expr& e);
// trig._fourier_constant (the part after the head check).
FourierConstant fourier_constant_core(const Expr& e);

// trig._constant_value: the value of e when e is a constant function of its symbols, else a null Expr.
Expr constant_value(const Expr& e);

// trig._exp_variables(e, info) (exposed for the tests): a null Expr when there is nothing to substitute; pi_var and
// pi_den receive (z, L) when z = exp(i pi/L) occurs.
Expr exp_variables(const Expr& e, Expr* pi_var, long* pi_den);

}  // namespace wolfsymb::zt
