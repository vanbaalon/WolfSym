// Internal: gcd and factorisation over Q(i) (not a public header).
//
// Polynomials live in a Space (generators..., I) reduced modulo I^2 + 1.
//  - gcd: modular. For primes p = 1 (mod 4), i maps to both square roots of
//    -1, the two F_p gcds give the Gaussian coefficients, which are combined
//    by CRT and rational reconstruction and accepted after exact trial
//    division.
//  - factorisation: the content in a main variable is factored recursively;
//    the primitive part by Trager's norm method (shift x -> x - s i, factor
//    the real norm over Q, take Q(i)-gcds with its factors). A factor whose
//    norm is an irreducible factor over Q is certified irreducible.
#pragma once

#include <utility>
#include <vector>

#include "poly/rational.hpp"

namespace wolfsymb::poly_detail {

// Monic gcd over Q(i) (leading coefficient 1 in the space's LEX order).
MP gcd_gaussian(const Space& s, const MP& a, const MP& b);

// f = unit * prod h^k with monic h irreducible over Q(i).
std::vector<std::pair<MP, long>> factor_gaussian(const Space& s, const MP& f, Num& unit);

// q = a / b over Q(i) when b divides a.
bool divides_gaussian(const Space& s, MP& q, const MP& a, const MP& b);

}  // namespace wolfsymb::poly_detail
