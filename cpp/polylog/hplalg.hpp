// Algebra of harmonic polylogarithms and single-valued HPLs.
//
// Conventions (Remiddi–Vermaseren, hep-ph/9905237; Maitre's HPL package, hep-ph/0507152): letters -1, 0, 1 with
// f_0 = 1/x, f_1 = 1/(1 - x), f_-1 = 1/(1 + x); H(a, w; x) = ∫_0^x f_a(t) H(w; t) dt, H(0^n; x) = log^n x / n!;
// the expression head hpl(x, a1, ..., an) = H(a1, ..., an; x) (a1 outermost).
//
//  - hpl_shuffle_expand: products of HPLs with the same argument as linear combinations (H_u H_v = Σ_{u ш v} H_w);
//  - hpl_at_one: H(w; 1), shuffle-regularised (H(0; 1) = H(1; 1) = 0), in MZVs / Euler sums;
//  - hpl_transform: H(w; f(x)) for f = 1 - x (letters 0, 1), -x, (1 - x)/(1 + x), in H(.; x) and constants:
//    the kernels are pulled back (1 - x: f_0 -> -f_1, f_1 -> -f_0; (1 - x)/(1 + x): f_0 -> -(f_1 + f_-1),
//    f_1 -> f_-1 - f_0, f_-1 -> -f_-1) and the constants fixed at x = 0, where f = 1;
//  - hpl_series: the expansion at x = 0 through x^n, with powers of log x;
//  - svhpl: single-valued HPLs L_w(z) (letters 0, 1) of F. Brown (C. R. Acad. Sci. Paris 338 (2004) 527) in the
//    form of Dixon–Duhr–Pennington (arXiv:1207.0186): L(z) = L_X(z) L~_Y(conj z), y0 = x0,
//    Z~(y0, y1) y1 Z~(y0, y1)^-1 = Z(x0, x1)^-1 x1 Z(x0, x1) with Z the (shuffle-regularised) Drinfeld associator;
//    the result is Σ c hpl(z, u) hpl(conj(z), v) with MZV coefficients (∂_z L_{a w} = f_a(z) L_w).
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

Expr hpl_shuffle_expand(const Expr& e);
Expr hpl_at_one(const std::vector<int>& word);
Expr hpl_at_one_raw(const std::vector<int>& word);  // the same in zeta/mzv calls, not reduced to a basis
// kind: "1-x", "-x", "(1-x)/(1+x)"
Expr hpl_transform(const std::vector<int>& word, const Expr& x, const std::string& kind);
Expr hpl_series(const std::vector<int>& word, const Expr& x, int order);
Expr svhpl(const std::vector<int>& word, const Expr& z);

}  // namespace wolfsymb
