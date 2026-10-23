// Polynomials and rational functions modulo a word-size prime p
// (Mathematica's Modulus -> p) on FLINT's nmod_mpoly.
//
// Rational coefficients are reduced modulo p (a denominator divisible by p
// raises DivisionByZeroError); results have coefficients in 0 .. p-1.
// Atoms other than symbols are independent indeterminates, as over Q; the
// imaginary unit is not supported.
#pragma once

#include <cstdint>

#include "expr/expr.hpp"

namespace wolfsymb {

Expr expand_mod(const Expr& e, uint64_t p);
// Canonical form N/D over F_p: gcd(N, D) = 1 and D monic in the LEX order.
Expr together_mod(const Expr& e, uint64_t p);
Expr factor_mod(const Expr& e, uint64_t p);
Expr gcd_mod(const Expr& a, const Expr& b, uint64_t p);

}  // namespace wolfsymb
