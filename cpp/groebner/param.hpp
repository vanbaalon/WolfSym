// Groebner bases over Q(t) by evaluation and interpolation.
//
// The F4 run is learned once (trace) at a random value of the parameter modulo a prime;
// every further point (prime, value of t) is a replay, i.e. pure linear algebra. Per prime,
// each coefficient of the reduced basis (monic in the generators) is reconstructed as a
// rational function of t from its values at enough points (checked on extra points); the
// numerator and monic denominator coefficients are then lifted over the primes by CRT and
// rational reconstruction, and the result is checked by an independent run at a fresh
// prime and value of t.
#pragma once

#include <optional>
#include <vector>

#include "groebner/f4.hpp"

namespace wolfsymb::gb {

// A coefficient in Q(t): numerator and monic denominator, low to high.
struct RatFun {
    std::vector<Num> num, den;
};
struct PTerm {
    std::vector<uint32_t> exp;
    RatFun coeff;
};
using PPoly = std::vector<PTerm>;

// Reduced basis over Q(t), each element monic (leading coefficient 1), sorted by decreasing
// leading monomial. Input terms have nvars + 1 exponents, the last one that of t;
// coefficients rational. nullopt when the method gives up (degrees beyond the point
// budget); the caller then uses the generic engine.
std::optional<std::vector<PPoly>> groebner_one_parameter(const std::vector<QPoly>& input, int nvars, OrderSpec order);

// Several parameters t_0..t_{k-1} (input exponents: nvars generators, then k parameters), by
// recursion: reconstruction in t_0 with the others fixed, then each coefficient of the
// numerator and of the monic denominator as a rational function of t_1, and so on. Each
// prime's result is turned into numerators over a common denominator modulo p, and those
// are lifted: the elements come back as polynomials in generators and parameters (exponents
// nvars + k), the numerators of the monic reduced basis over the monic lcm of its
// denominators. nullopt when the method gives up.
std::optional<std::vector<QPoly>> groebner_parameters(const std::vector<QPoly>& input, int nvars, int nparams, OrderSpec order);

}  // namespace wolfsymb::gb
