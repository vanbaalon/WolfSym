// Single-valued harmonic polylogarithms as first-class objects, and the tools built on them.
//
// Heads (letters 0, 1; the argument first, like hpl):
//   svhpl(z, a1, ..., an)  Brown's L_w(z) in the HPL convention: d/dz L(a w; z) = f_a(z) L(w; z) with
//                          f_0 = 1/z, f_1 = 1/(1 - z); holomorphic part H(w; z) (F. Brown, C. R. Acad. Sci. Paris
//                          338 (2004) 527; Dixon-Duhr-Pennington, arXiv:1207.0186);
//   svmpl(z, a1, ..., an)  the same object in the G convention, d/dz svmpl(z, 1, w) = svmpl(z, w)/(z - 1):
//                          svmpl(z, w) = (-1)^#1(w) svhpl(z, w);
//   zSum(n, b1, ..., bk)   the nested sum Z_b(n) = sum_{n >= i1 > i2 > ... > ik >= 1} i1^-b1 ... ik^-bk.
//
// Every function that takes or returns words has a convention argument "H" (svhpl) or "G" (svmpl); tables are then
// read in that basis, and results are written with the head of that convention.
//
// The expansion L_w(z) = sum c H(u; z) H(v; zb) comes from L(z) = L_X(z) L~_Y(zb), y0 = x0, with y1 fixed by the
// Drinfeld associator (cpp/polylog/hplalg.cpp has the conventions); y1, the images of words under x1 -> y1 and the
// right factor are built once per weight and cached.
#pragma once

#include <map>
#include <string>
#include <tuple>
#include <vector>

#include <flint/acb.h>

#include "expr/expr.hpp"

namespace wolfsymb {

using SVWord = std::vector<int>;
using SVLin = std::map<SVWord, Expr>;  // sum c_w L_w (H convention unless a function says otherwise)

// ---- heads
// Whether e is svhpl(z, w) or svmpl(z, w) with letters 0, 1: z, the word, and the sign s with e = s L_w (H).
bool sv_call(const Expr& e, Expr& z, SVWord& w, long& sign);
// svhpl(z, w) ("H") or svmpl(z, w) ("G").
Expr sv_head(Context* ctx, const Expr& z, const SVWord& w, const std::string& conv = "H");
// sum c_w L_w (H convention) written with the heads of conv.
Expr sv_lin_expr(Context* ctx, const SVLin& f, const Expr& z, const std::string& conv = "H");
void register_svhpl_head_traits();

// ---- the expansion in products of HPLs
// L_w (H) = sum c H(u; z) H(v; zb): [(u, v, c)], c in MZVs.
std::vector<std::tuple<SVWord, SVWord, Expr>> sv_expansion(const SVWord& w);
// L_w in the convention conv as a sum of hpl(z, u) hpl(zb, v); zb defaults to conjugate(z).
Expr sv_expanded(const SVWord& w, const Expr& z, const Expr& zb = Expr(), const std::string& conv = "H");
// Every svhpl/svmpl call of e replaced by its expansion (zb: the antiholomorphic variable, default conjugate(arg)).
Expr sv_expand(const Expr& e, const Expr& zb = Expr());

// ---- reduction to the L basis (item 1)
// e: svhpl/svmpl calls of z (other arguments are rewritten first, sv_rewrite), products of hpl(z, .), hpl(zb, .),
// log z, log(1 - z), log zb, log(1 - zb), with z-free coefficients. Returns c with e = sum c_w L_w in conv.
// Raises E_NOT_SINGLE_VALUED when e is not single-valued.
SVLin sv_coefficients(const Expr& e, const Expr& z, const Expr& zb = Expr(), const std::string& conv = "H");
Expr sv_reduce(const Expr& e, const Expr& z, const Expr& zb = Expr(), const std::string& conv = "H");
bool sv_is_single_valued(const Expr& e, const Expr& z, const Expr& zb = Expr());
// Products of svhpl/svmpl calls with the same argument as sums (shuffle).
Expr sv_shuffle(const Expr& e);

// ---- the symmetries of the sphere with three punctures (item 2)
// kind: "1-z", "1/z", "z/(z-1)", "1-1/z", "1/(1-z)", "conj" (z -> zb). L_w(phi(z)) = sum c_v L_v(z), both in conv.
SVLin sv_transform_table(const SVWord& w, const std::string& kind, const std::string& conv = "H");
Expr sv_transform(const SVWord& w, const Expr& z, const std::string& kind, const std::string& conv = "H");
// Every svhpl/svmpl(phi(z), w) and svhpl/svmpl(phi(zb), w), phi one of the six maps, written in L_v(z).
Expr sv_rewrite(const Expr& e, const Expr& z, const Expr& zb = Expr());

// ---- values and expansions (item 3)
// The shuffle-regularised L_w(1) (H(0; 1) = H(1; 1) = 0); basis "mzv" (reduced MZVs) or "zetaSV".
Expr sv_at_one(const SVWord& w, const std::string& conv = "H", const std::string& basis = "mzv");
// L_w = sum_p L^p sum c H(u; z) H(v; zb), L = log|z|^2, u, v without trailing zeros: [(p, u, v, c)].
std::vector<std::tuple<int, SVWord, SVWord, Expr>> sv_expansion_at_zero(const SVWord& w, const std::string& conv = "H");
// The same as an expression; point "0", "1" (in hpl(1 - z), L = log|1 - z|^2) or "inf" (in hpl(1/z), L = log|z|^-2).
Expr sv_series(const SVWord& w, const Expr& z, const std::string& point, const Expr& L, const Expr& zb = Expr(),
               const std::string& conv = "H");
// sum_p L^p [z^n zb^n] of the expansion at 0, for n >= 1, in zSum(n - 1, ...) and powers of n.
Expr sv_diagonal(const SVWord& w, const Expr& n, const Expr& L, const std::string& conv = "H");
// Wirtinger derivatives of a single-valued combination (written back in conv).
Expr sv_dz(const Expr& e, const Expr& z, const std::string& conv = "H");
Expr sv_dzbar(const Expr& e, const Expr& z, const std::string& conv = "H");

// ---- integration by parts with the Koba-Nielsen measure |z|^(2s-2) |1-z|^(2t-2) d^2z (item 4)
// kind "z": an integrand g with int |z|^2 f = int g; kind "1-z": with |1 - z|^2 f.
Expr kn_shift(const Expr& f, const Expr& z, const Expr& s, const Expr& t, const std::string& kind,
              const std::string& conv = "H");
// With A(s, t) = int_{s,t} f: kind "st" gives g with int_{s,t} g = A(t, s), "su": A(u, t), "tu": A(s, u),
// u = -s - t (z -> 1 - z; z -> 1/z with the |z|^2 shift; z -> z/(z - 1) with the |1 - z|^2 shift).
Expr kn_crossing(const Expr& f, const Expr& z, const Expr& s, const Expr& t, const std::string& kind,
                 const std::string& conv = "H");
// (f + f(zb))/2: the part of f that survives the integration.
Expr kn_symmetrize(const Expr& f, const Expr& z, const std::string& conv = "H");

// ---- nested sums and regularised MZVs (items 5, 6)
Expr zsum_call(Context* ctx, const Expr& n, const std::vector<int>& b);
// [x^n] H(w; x) for w without trailing zeros: n^-m1 Z_{m2...mk}(n - 1).
Expr hpl_coefficient(const SVWord& w, const Expr& n);
// sum_{n >= 0} Z_b(n) x^n = H(w(b); x)/(1 - x).
Expr zsum_generating(const std::vector<int>& b, const Expr& x);
// Products of zSum calls with the same upper bound as sums (stuffle).
Expr zsum_stuffle(const Expr& e);
// zeta(n + 2 eps, b1, ..., bk) = sum_{m1 > m2 > ...} m1^-(n + 2 eps) m2^-b1 ... continued to n <= 1, through
// eps^0 (Laurent polynomial; EulerGamma kept): arXiv:2607.21139 App. D, (D.12) for n <= 0, (D.14)-(D.15) for n = 1.
Expr zeta_reg(int n, const std::vector<int>& b, const Expr& eps);

// ---- words
int sv_ones(const SVWord& w);
// The orbit of w under reversal and 0 <-> 1, and its smallest element (lexicographic, shorter words first).
std::vector<SVWord> sv_word_orbit(const SVWord& w);
SVWord sv_canonical_word(const SVWord& w);

// ---- numerics: out = L_w(z) (H convention) times sign
void svhpl_acb(acb_t out, const SVWord& w, long sign, const acb_t z, slong prec);

}  // namespace wolfsymb
