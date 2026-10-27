// Certified roots of univariate polynomials with rational coefficients, and rational
// functions evaluated at them (for the solutions of polynomial systems).
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "expr/expr.hpp"
#include "numeric/eval.hpp"

namespace wolfsymb {

// For each complex root theta of the squarefree polynomial f (coefficients low to high,
// rational numbers): {theta, num_1(theta)/den(theta), ...}, as balls with the requested
// digits. Roots are ordered as FLINT's arb_fmpz_poly_complex_roots: the real roots in
// increasing order, then the others by real part (conjugate pairs together, negative
// imaginary part first). Real roots have an exact zero imaginary part.
std::vector<std::vector<BallResult>> evaluate_at_roots(const std::vector<Expr>& f, const std::vector<std::vector<Expr>>& nums,
                                                       const std::vector<Expr>& den, long digits);

// The same for the real roots only (increasing), isolated by Descartes' rule of signs with
// Vincent-Collins-Akritas bisection on the integer polynomial and refined by bisection
// with ball-arithmetic sign tests: much cheaper than all complex roots when few are real.
std::vector<std::vector<BallResult>> evaluate_at_real_roots(const std::vector<Expr>& f,
                                                            const std::vector<std::vector<Expr>>& nums,
                                                            const std::vector<Expr>& den, long digits);

// Isolating intervals of the real roots of a squarefree integer polynomial (decimal coefficient strings, low to
// high), increasing, as exact "p/q" strings: lo == hi for an exactly found root, otherwise f(lo) f(hi) < 0 with a
// single root inside. Vincent-Collins-Akritas, so cheap when few roots are real.
std::vector<std::pair<std::string, std::string>> isolate_real_roots(const std::vector<std::string>& coeffs);

}  // namespace wolfsymb
