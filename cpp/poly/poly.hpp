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

// The exact lift of radicals of symbols: every symbol x occurring with rational non-integer exponents
// (anywhere in e, also inside calls; `keep` excepted) is replaced by u^q, q the lcm of the
// denominators, so x^(p/q) becomes u^p (u = x^(1/q) on the principal branch, as L0 already assumes).
// `down` receives u -> x^(1/q) to map results back; e is returned unchanged when there is nothing to lift.
Expr lift_symbol_radicals(const Expr& e, ExprMap<Expr>& down, const Expr& keep = Expr());
Expr cancel(const Expr& e);
// together, fraction, factor, numerator and denominator keep the canonical forms of the last expressions they
// converted on each thread (a small table; repeated questions about one node skip the conversion). Empties the
// tables of all threads, e.g. so that a benchmark times fresh inputs cold.
void clear_poly_memo();
// (numerator, denominator), both with integer coefficients.
std::pair<Expr, Expr> fraction(const Expr& e);

// Factorisation (catalogue 017): over Q for real coefficients, over Q(i)
// otherwise (monic irreducible factors times a Gaussian constant).
Expr factor(const Expr& e);
// gaussian = true factors over Q(i) even when the coefficients are real
// (x^2 + 1 -> (x - I)*(x + I)); inputs with non-real coefficients always are.
Expr factor(const Expr& e, bool gaussian);
// Monic gcd of two polynomials over Q, or over Q(i) when a coefficient is
// non-real (catalogue 026).
Expr gcd_poly(const Expr& a, const Expr& b);
// Resultant of two polynomials with respect to x, and discriminant (rational coefficients).
Expr resultant(const Expr& a, const Expr& b, const Expr& x);
Expr discriminant(const Expr& a, const Expr& x);

// Coefficient of a monomial in the expanded form (catalogue 023), and degree
// in a generator (catalogue 024).
Expr coeff(const Expr& e, const Expr& monomial);
long degree(const Expr& e, const Expr& var);
// Coefficients of a Laurent polynomial in the generators (symbols or atoms such as log(u)):
// (exponents, coefficient) pairs of the expanded form, sorted by exponents, zero ones
// omitted. Throws when a generator occurs other than with an integer power.
std::vector<std::pair<std::vector<long>, Expr>> coefficients(const Expr& e, const std::vector<Expr>& gens);
// The same coefficients, each a normalised rational function of the other symbols (together):
// the expression is brought to N/D first and only N is expanded. When D involves a generator the
// result is that of coefficients().
std::vector<std::pair<std::vector<long>, Expr>> coefficients_rational(const Expr& e, const std::vector<Expr>& gens);

// Exact zero test for rational expressions in symbols only (used by
// equivalent): returns nullopt when the expression has non-rational atoms.
std::optional<bool> is_rational_zero(const Expr& e);
// True when the expression is a rational function of symbols only (no calls,
// constants or radicals), i.e. its canonical form decides equality.
bool is_rational_in_symbols(const Expr& e);

}  // namespace wolfsymb
