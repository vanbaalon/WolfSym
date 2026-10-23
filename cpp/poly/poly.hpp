// Polynomial and rational-function kernels on FLINT (V1 §5.2).
//
// Expressions are converted to multivariate polynomials whose generators are
// the symbols and the non-polynomial atoms (calls, non-integer powers,
// radicals), ordered canonically. Coefficients live in Q(i): the imaginary
// unit is an extra generator I, reduced by I^2 = -1, so FLINT's fast Q kernels
// do all the work.
#pragma once

#include <memory>
#include <optional>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct Budget {
    long max_terms = -1;      // -1: unlimited
    double max_seconds = -1;  // -1: unlimited
};

// Algebraic expansion (catalogue 015): distributes products and positive
// integer powers of sums; does not descend into function arguments or
// denominators that are sums. Throws ExpansionBudgetExceeded before
// allocating more than budget.max_terms terms.
Expr expand(const Expr& e, const Budget& budget = {});

// Canonical rational-function form (catalogues 019, 020, 022): numerator and
// denominator coprime over Q(i), denominator real, primitive, with positive
// leading coefficient. Non-rational atoms are treated as independent
// indeterminates. together() and cancel() both return this form (V1 §5.6).
Expr together(const Expr& e);
Expr cancel(const Expr& e);
// (numerator, denominator), both with integer coefficients.
std::pair<Expr, Expr> fraction(const Expr& e);

// Factorisation over Q (catalogue 017). Throws UnsupportedDomainError if the
// expression has non-real coefficients (Gaussian factorisation is not in v0).
Expr factor(const Expr& e);
// Monic gcd of two polynomials over Q (catalogue 026).
Expr gcd_poly(const Expr& a, const Expr& b);

// Coefficient of a monomial in the expanded form (catalogue 023), and degree
// in a generator (catalogue 024).
Expr coeff(const Expr& e, const Expr& monomial);
long degree(const Expr& e, const Expr& var);

// Exact zero test for rational expressions in symbols only (used by
// equivalent): returns nullopt when the expression has non-rational atoms.
std::optional<bool> is_rational_zero(const Expr& e);
// True when the expression is a rational function of symbols only (no calls,
// constants or radicals), i.e. its canonical form decides equality.
bool is_rational_in_symbols(const Expr& e);

}  // namespace wolfsymb
