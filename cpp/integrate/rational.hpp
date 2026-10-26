// Integration of rational functions (integration plan P4, C1): Hermite reduction and the
// Lazard-Rioboo-Trager algorithm on FLINT, the rootSum head (sums over the roots of a
// polynomial) and the conversion of logarithmic parts to explicit real logarithms and
// arctangents (Rioboo's algorithm, so results are continuous on the real line).
//
// References: M. Bronstein, Symbolic Integration I, 2nd ed., ch. 2 (HermiteReduce,
// IntRationalLogPart, LogToAtan, LogToReal); R. Rioboo, "Real algebraic closure of an
// ordered field: implementation in Axiom" (ISSAC 1992).
#pragma once

#include <optional>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::ratint {

// One logarithmic part: the sum over the roots a of R of C(a) * log(S(a, x)).
// R is a polynomial in t, irreducible over Q with integer coefficients and positive leading
// coefficient; C is a polynomial in t of degree < deg R (t itself for Lazard-Rioboo-Trager);
// S is monic in x with coefficients that are polynomials in t of degree < deg R.
struct LogPart {
    Expr R;
    Expr C;
    Expr S;
    // When S is linear in x (each root a belongs to one pole r = -S(a, 0)): the same part as Mathematica writes
    // it, rootSum(G, form, t) over the poles, G the irreducible factor of the denominator and
    // form = A(t)/D'(t) log(x - t) (residue times log). Null otherwise.
    Expr G;
    Expr form;
    // With G: the residue at the pole t as a polynomial in t of degree < deg G (form = Cpole(t) log(x - t)
    // at the roots of G). The explicit form is then also built over the poles (their tower is usually
    // simpler than the tower of the residues).
    Expr Cpole;
};

struct RationalIntegral {
    Expr polynomial;           // the integral of the polynomial part
    Expr rational;             // the rational part (Hermite reduction)
    std::vector<LogPart> logs; // the logarithmic part
};

// The integral of f, a rational function of x with rational coefficients (nullopt when f is
// not one: other symbols, radicals, functions or non-real coefficients). t: the symbol used
// for the roots in the logarithmic parts.
std::optional<RationalIntegral> integrate_rational(const Expr& f, const Expr& x, const Expr& t);

// How logarithmic parts are written (integrate(..., rational_forms=...)):
//   Auto      explicit real form when it is verified and has at most max(max_leaves, 3 leaf_count(rootSum))
//             leaves; forms that need a non-pure cubic (cosine form or Cardano) only when not longer than the
//             rootSum;
//   Radicals  the shortest verified explicit form, whatever its size (up to kRadicalsMaxLeaves leaves),
//             including cosine forms (three real roots) and Cardano's formula for cubics;
//   RootSum   rootSum for every part whose residue polynomial has degree >= 3.
enum class Forms { Auto = 0, Radicals = 1, RootSum = 2 };
constexpr long kRadicalsMaxLeaves = 20000;

// The logarithmic part as explicit real logarithms and arctangents (Rioboo): real roots give
// C(a) log S(a, x), complex pairs a = u +- i v give Re C log(A^2 + B^2) + Im C LogToAtan(A, B)
// with S(a, x) = A + i B, a sum of arctangents of polynomials. The roots are written in
// radicals for deg R <= 2, pure cubics and quartics that split over a real quadratic field;
// nullopt otherwise or when the result has more than max_leaves leaves.
//
// Roots: radicals for deg R <= 2, pure cubics and quartics with a rational or real-quadratic root of Ferrari's
// resolvent; otherwise, for deg R = 2^a (3^b with cubic steps) up to 16, a real radical tower built from
// FLINT's exact algebraic numbers by descent along blocks of conjugates (quadratic towers, cubic steps). Every
// candidate is verified exactly in its tower: the roots satisfy R, are deg R distinct numbers, and the
// arctangents differentiate to Rioboo's (A' B - A B')/(A^2 + B^2). The shortest candidate is returned.
std::optional<Expr> log_part_explicit(const LogPart& part, const Expr& x, const Expr& t, long max_leaves);

// The same under a policy (see Forms); uses_cubic, when given, tells whether the form has a non-pure cubic.
std::optional<Expr> log_part_explicit_mode(const LogPart& part, const Expr& x, const Expr& t, Forms mode,
                                           long max_leaves = 600, bool* uses_cubic = nullptr);

// The part as rootSum: over the poles (G, form) when available, else rootSum(R, C log S, t).
Expr log_part_root_sum(const LogPart& part, const Expr& t);

// The whole integral: polynomial + rational part + explicit logarithmic parts (rootSum
// where the explicit form is not available or larger than max_leaves leaves).
std::optional<Expr> integrate_rational_expr(const Expr& f, const Expr& x, const Expr& t, long max_leaves = 600,
                                            Forms mode = Forms::Auto);

// ---------------------------------------------------------------- rootSum(p, form, t)

// The automatic value of rootSum(p, form, t) (called when the expression is built): the sum
// over the roots of p (with multiplicity) of form, exactly, when p is a polynomial in t with
// rational coefficients and form is a rational function of t and at most one other symbol with
// rational coefficients; form free of t gives deg(p) form; degree 1 substitutes the root.
// nullopt: the expression stays as it is.
std::optional<Expr> root_sum_value(const Expr& p, const Expr& form, const Expr& t);

// rootSum terms in e replaced by explicit forms where possible: p split over Q into linear
// and (with form C(t) log S(t, x)) the real conversion of log_part_explicit; others unchanged.
Expr root_sum_explicit(const Expr& e, long max_leaves = 600);

// Partial derivative helpers for the kernel's diff: d/dx rootSum(p, form, t).
Expr root_sum_diff(const Expr& rs, const Expr& x);

bool is_root_sum(const Expr& e);

}  // namespace wolfsymb::ratint
