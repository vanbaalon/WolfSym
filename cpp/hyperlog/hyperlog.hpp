// Hyperlogarithms in several variables: the fibration basis and symbolic integration over (0, oo)^n
// (E. Panzer, "Algorithms for the symbolic integration of hyperlogarithms with applications to Feynman integrals",
// Comput. Phys. Commun. 188 (2015) 148, arXiv:1403.3385; F. Brown, arXiv:0804.1660), the core of HyperInt; and the
// fibration basis of PolyLogTools (C. Duhr, F. Dulat, arXiv:1904.07279, ToFibrationBasis), computed exactly.
//
// Conventions: L_w(z) = G(s1, ..., sn; z) = mpl(z, s1, ..., sn), d/dz L_{s w}(z) = L_w(z)/(z - s), shuffle-regularised
// at 0 (L_0(z) = log z). A function is kept in fibration form for an order of variables z1, ..., zn:
//   sum c(z) prod_k L_{w_k}(z_k),  the letters of w_k rational in z_(k+1), ..., zn (and parameters).
// The constants of an integration are the regularised limits Reg_{x -> oo} L_u(x) =: C_u with letters depending on the
// remaining variables; they are rewritten in fibration form through d C_u (Panzer eq. (2.27)), with the boundary value
// Reg_{z -> 0} C_u by rescaling (Lemma 2.9) and the decomposition into words ending in letters of minimal vanishing
// degree (§2.5). Numbers C_u (letters free of every variable) are mapped by x = y/(1 - y) to G(...; 1), shuffle-
// regularised (G(0; 1) = G(1; 1) = 0): multiple zeta values and alternating sums for letters 0, -1, otherwise mpl(1, ...).
// Any G(s; e) (and hpl, polyLog, log of rational functions) is brought into this form through the Moebius map
// x -> x/(e - x): G(s1..sn; e) = C_{Phi(w)}, Phi(w_s) = w_{s/(e - s)} - w_{-1}, after trailing zeros are shuffled out.
//
// Region: every variable in (0, oo). The functions of the input must be analytic there (E_CONTOUR; letters checked at
// positive points). Letters on the positive axis that arise in between are spurious singularities of the pieces: every
// path passes above them, and the constants are computed by splitting the path there (Panzer, Lemma 2.18; HyperInt
// breakUpContour). The total does not depend on the side, so the terms i pi of the half circles must cancel after each
// integration (checked, E_CONTOUR). A polynomial that is not linear
// in the variable integrated next (and does not factor into linear ones) makes the integrand not linearly reducible in
// that order (E_NOT_LINEARLY_REDUCIBLE). Divergences at the boundaries are reported (E_DIVERGENT) unless allowed.
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::hyperlog {

// expr (rational functions times logs of rational functions, mpl, hpl, polyLog of rational arguments) in the
// fibration basis of vars: sum c prod_k mpl(vars[k], w_k), the letters of w_k free of vars[0..k].
Expr fibration_basis(const Expr& expr, const std::vector<Expr>& vars);

// int_0^oo ... int_0^oo expr d(integrate[0]) ... d(integrate[m-1]) (integrate[0] first), the result in the
// fibration basis of keep (constants: reduced MZVs, alternating sums, mpl(1, ...)).
Expr integrate(const Expr& expr, const std::vector<Expr>& integrate, const std::vector<Expr>& keep = {},
               bool allow_divergent = false);

// A primitive F of expr in x (dF/dx = expr): expr = sum R(x) mpl(x, w) with letters free of x (logs and other
// polylogarithms are brought into that form first), F as sum R'(x) mpl(x, w').
Expr primitive(const Expr& expr, const Expr& x);

// The expansion of every mpl(x, w) with letters free of x (and hpl(x, w)) at x = 0 through x^order, with powers of
// log x (PolyLogTools ExpandPolyLogs).
Expr g_series(const Expr& expr, const Expr& x, int order);

}  // namespace wolfsymb::hyperlog
