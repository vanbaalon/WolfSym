// Polynomial toolkit kernels (plan-core C2): square-free factorisation over Q, division by a list of
// polynomials in a monomial order (PolynomialReduce), and isolating intervals of the real roots of a
// square-free integer polynomial.
#pragma once

#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

// Square-free factorisation of a rational function over Q: constant * prod g_i^k_i with the g_i
// primitive, square-free, pairwise coprime and of positive leading coefficient (in the canonical
// lex order). Denominator factors have negative exponents. The constant is an exact number Expr.
struct SquareFree {
    Expr constant;
    std::vector<std::pair<Expr, long>> factors;
};
SquareFree factor_square_free(const Expr& e);

// Division of f by polys (in this order) in the monomial order "lex" | "deglex" | "degrevlex" of the
// generators gens (the first is the largest): f = sum q_i polys_i + r, no term of r divisible by a
// leading term of polys_i. All symbols must be in gens; coefficients are rational.
std::pair<std::vector<Expr>, Expr> polynomial_reduce(const Expr& f, const std::vector<Expr>& polys,
                                                     const std::vector<Expr>& gens, const std::string& order);

// Isolating intervals [lo, hi] (exact dyadic rationals as "p/q" strings) of the real roots of the
// square-free polynomial with integer coefficients (decimal strings, low to high), increasing.
// Each interval contains exactly one root of the polynomial.
std::vector<std::pair<std::string, std::string>> real_root_intervals(const std::vector<std::string>& coeffs);

// Univariate fast paths over Q (throw UnsupportedDomainError when the arguments are not rational polynomials in x;
// the callers then use their general path). Division is FLINT's fmpq_poly_divrem.
std::pair<Expr, Expr> polynomial_divrem_q(const Expr& p, const Expr& q, const Expr& x);
// Monic lcm of two polynomials over Q in any number of variables (0 if either is 0).
Expr lcm_poly_q(const Expr& a, const Expr& b);
// Polynomial of least degree through the points (xs[i], ys[i]) ("p/q" strings); ValueError for equal abscissae.
Expr interpolate_q(const std::vector<std::string>& xs, const std::vector<std::string>& ys, const Expr& x);
// Complete functional decomposition [g1, ..., gk] (outermost first) of a polynomial over Q.
std::vector<Expr> decompose_q(const Expr& f, const Expr& x);

// Real-root intervals (lo, hi, multiplicity) of a polynomial over Q, exact "p/q" strings (the algorithm of
// polytools.root_intervals); `width` is "" or a positive rational the intervals are bisected to.
std::vector<std::tuple<std::string, std::string, long>> root_intervals_q(const Expr& p, const Expr& x, const std::string& width);

}  // namespace wolfsymb
