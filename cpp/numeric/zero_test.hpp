// Zero test for expressions whose canonical rational form treats transcendental
// constants as independent atoms (audit A2): log 6 - log 2 - log 3 and
// zeta(2) - pi^2/6 are zero although together() says otherwise.
//
//  1. together(e) == 0 decides "zero".
//  2. Otherwise, if e contains special constants (logs of numbers, zeta values,
//     multiple zeta values, pi, EulerGamma), they are normalised: logs of rationals
//     are split into logs of primes, zeta(2k) becomes a rational multiple of pi^2k,
//     MZVs and Euler sums are reduced by zeta_reduce; a zero canonical form of the
//     result decides "zero".
//  3. A nonzero canonical form proves "nonzero" only when every atom is a symbol
//     (atoms such as sqrt(17) and cos(atan(1/4)) can be related). Otherwise a closed
//     constant is "nonzero" when its ball excludes zero; with free symbols, when the
//     ball excludes zero at some rational point. Balls that keep containing zero
//     give "unknown".
#pragma once

#include <optional>

#include "expr/expr.hpp"

namespace wolfsymb {

// true: zero; false: nonzero; nullopt: undecided (never a guess).
std::optional<bool> constant_is_zero(const Expr& e);

// True when e contains constants that together() cannot relate (cheap scan).
bool has_special_constants(const Expr& e);

// Logs of rationals into logs of primes, zeta(2k) into pi^2k, MZVs reduced.
Expr normalize_constants(const Expr& e);

}  // namespace wolfsymb
