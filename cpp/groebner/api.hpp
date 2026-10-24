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
                                 unsigned long modulus = 0, gb::F4Stats* stats = nullptr, gb::QStats* qstats = nullptr,
                                 bool monte_carlo = false);

// Rational univariate representation of a zero-dimensional radical system with coefficients
// in Q: t = sum weights[i] gens[i], m(t) = 0, gens[i] = g[i](t) / m'(t) (coefficient lists,
// low to high). dimension: the number of solutions (0: none). Throws for positive-
// dimensional or non-radical systems, and for coefficients outside Q.
struct RURResult {
    std::vector<Expr> weights, m, mu;
    std::vector<std::vector<Expr>> g;
    long dimension = 0;
};
RURResult rational_univariate_representation(const std::vector<Expr>& polys, const std::vector<Expr>& gens);

// The solutions grouped by the irreducible factors f of m over Q: on f(theta) = 0 the
// coordinates are h[i](theta) = g[i](theta) / m'(theta) mod f (deg h[i] < deg f). The
// multiplicity is that of f in mu (1 for every factor when mu = m).
struct RURFactor {
    std::vector<Expr> f;
    long multiplicity = 1;
    std::vector<std::vector<Expr>> h;
};
std::vector<RURFactor> rur_split(const std::vector<Expr>& m, const std::vector<Expr>& mu, const std::vector<std::vector<Expr>>& g);

}  // namespace wolfsymb
