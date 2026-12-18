// Single-valued multiple polylogarithms with arbitrary constant letters, the head svmpl(z, a1, ..., an) = cG(a1..an; z):
//   d/dz cG(a, w; z) = cG(w; z)/(z - a),  single-valued,  cG(0^n; z) = log^n|z|^2/n!,  cG(w; 0) = 0 otherwise
// (F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al., arXiv:1606.08807; C. Duhr, F. Dulat,
// arXiv:1904.07279, section 9: cG, SV, cGIntegrate; O. Schnetz, arXiv:1302.6445).
//
// Construction. With L_X(z) = sum_w G(w; z) w the generating series, cL(z) = L_X(z) L~bar_Y(zb) (letters conjugated,
// words reversed, x_a -> y_a) is single-valued when y_a = cL(a)^-1 x_a cL(a), cL(a) the value at z = a regularised by
// log|z - a|^2 -> 0. So the constants of every expansion are single-valued values of lower weight, written as
// svmpl(1, ratios of letters) after rescaling (letters 0, 1: multiple zeta values). Consequences used below:
//   d/dzb cL = cL sum_a y_a/(zb - ab),                     (svg_dzbar)
//   cL(z) = cL^(letters - c)(z - c) cL(c),                 (svg_shift, expansions at any point)
//   int d^2z/pi f = Res_oo F - sum_a Res_a F, dF/dz = f,   (svg_plane_integral; residue theorem, Schnetz)
// Letters are numbers or symbols; the conjugate of a symbol is conjugate(symbol). Letters depending on zb (poles at
// z = zb) are not supported.
#pragma once

#include <string>
#include <vector>

#include <flint/acb.h>

#include "expr/expr.hpp"

namespace wolfsymb {

// Every svmpl (svhpl) call as a sum of products mpl(z, u) mpl(zb, v) with svmpl(1, .) constants. zb: default
// conjugate(argument). With a number as argument and letters that are not numbers (svmpl(1, z/(z-1), 1)) the products
// are regularised at the argument and zb stands for the conjugate of the only symbol of the letters.
Expr svg_expand(const Expr& e, const Expr& zb = Expr());

// In the following e = sum R(z, zb) prod svmpl(z, w), R rational in z and zb (default conjugate(z)).
Expr svg_dz(const Expr& e, const Expr& z, const Expr& zb = Expr());
Expr svg_dzbar(const Expr& e, const Expr& z, const Expr& zb = Expr());
// The complex conjugate, written in svmpl(z, .) again.
Expr svg_conjugate(const Expr& e, const Expr& z, const Expr& zb = Expr());
// svmpl(z, w) written in svmpl(z - c, letters - c); c = infinity ("oo"): in svmpl(1/z, .).
Expr svg_shift(const Expr& e, const Expr& z, const Expr& c, bool at_infinity);
// The expansion at z = c (or infinity): sum of (z-c)^i (zb-cb)^j L^p, L = log|z - c|^2, for i, j <= order (at
// infinity: powers of 1/z, 1/zb, L = log|1/z|^2).
Expr svg_series(const Expr& e, const Expr& z, const Expr& c, bool at_infinity, const Expr& L, int order,
                const Expr& zb = Expr());
struct SvTerm {
    int i, j, log;  // t^i tb^j L^log
    Expr c;
};
std::vector<SvTerm> svg_series_terms(const Expr& e, const Expr& z, const Expr& c, bool at_infinity, int order,
                                     const Expr& zb = Expr());
// A single-valued primitive in z (wrt = "z") or zb ("zbar").
Expr svg_integrate(const Expr& e, const Expr& z, const std::string& wrt, const Expr& zb = Expr());
// int_C d^2z/pi e (d^2z = dRe z dIm z); E_DIVERGENT when it does not converge.
Expr svg_plane_integral(const Expr& e, const Expr& z, const Expr& zb = Expr());
// The same over |z - a| > eps at 0 and at every singular point a, |z| < 1/eps: the coefficients of log(eps)^q, q = 0, 1,
// ... up to terms vanishing with eps (P. Vanhove, F. Zerbini, arXiv:1812.03018). Powers of 1/eps: E_DIVERGENT.
std::vector<Expr> svg_plane_integral_cutoff(const Expr& e, const Expr& z, const Expr& zb = Expr());
// Every svmpl(x, a1, ..., an) with x and a_i rational in z in the basis svmpl(z, w), letters free of z (products
// shuffled): total differential in z, the constant from the regularised limit z -> 0. The differences of the a_i, x and 0
// must factor into linear polynomials in z.
Expr svg_fibration(const Expr& e, const Expr& z, const Expr& zb = Expr());
// The single-valued map on functions of z: mpl, hpl, polyLog, log -> svmpl, MZVs -> their single-valued versions.
Expr svg_map(const Expr& e);

// The value of svmpl(z, letters) (numeric letters).
void svgpl_acb(acb_t out, const std::vector<Expr>& letters, const Expr& zexpr, const acb_t z, slong prec);

}  // namespace wolfsymb
