// Expression-level entry points of the Groebner engine.
#pragma once

#include <string>
#include <vector>

#include "algebra/quotient.hpp"
#include "expr/expr.hpp"
#include "groebner/f4.hpp"

namespace wolfsymb {

// Reduced Groebner basis of the polynomials in the generators, sorted by decreasing
// leading monomial. Coefficients in Q(i) go to F4 (multi-modular over Q, Gaussian ones
// through primes p = 1 mod 4; over F_p when modulus > 0, rational only); parameters
// (other symbols) go to the generic engine over Q(i)(parameters). stats, when given, receives the F4 counters (modulus > 0 only).
std::vector<Expr> groebner_basis(const std::vector<Expr>& polys, const std::vector<Expr>& gens, MonomialOrder order,
                                 unsigned long modulus = 0, gb::F4Stats* stats = nullptr);

}  // namespace wolfsymb
