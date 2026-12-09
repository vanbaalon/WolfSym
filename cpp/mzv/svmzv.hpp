// Single-valued multiple zeta values (F. Brown, "Single-valued motivic periods and multiple zeta values",
// Forum Math. Sigma 2 (2014), arXiv:1309.5309).
//
// The single-valued map sv is a ring homomorphism on (motivic) MZVs with sv(ζ(2)) = 0 and
// sv(ζ(2n+1)) = 2 ζ(2n+1). It is computed in Brown's f-alphabet:
//   φ : MZV → Q<f3, f5, ...> ⊗ Q[f2],  φ(ξ) = Σ_{r odd} f_r φ(∂_r ξ) (+ a pure f2 term at even weight),
// with ∂_r the coefficient of ζ(r) in the left factor of the infinitesimal coaction
//   D_r I(a0; a1..aN; aN+1) = Σ_p I^L(a_p; a_{p+1}..a_{p+r}; a_{p+r+1}) ⊗ I(a0; a1..a_p, a_{p+r+1}..aN; aN+1),
// φ multiplicative on the generators of the Data Mine basis (zeta_generators), φ(ζ(2n+1)) = f_{2n+1},
// φ(ζ(2)) = f2; then  sv(w) = Σ_{uv = w} u ш reverse(v)  on f-words, f2 ↦ 0, and φ^-1 back to MZVs
// (exact, weight by weight). The result does not depend on the free choices in φ (Brown).
//
// Words follow the WolfSymb order: zeta(s1, ..., sk) = Σ_{n1 > ... > nk ≥ 1} Π n_j^-s_j (s1 on the largest
// index); Brown's papers write the reverse (his ζ(3,5) is our zeta(5, 3)). Single-valued values are written
// zetaSV(s1, ..., sk) = sv(zeta(s1, ..., sk)) in expressions.
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"
#include "mzv/reduce.hpp"

namespace wolfsymb {

// sv(ζ(w)) as a polynomial in the Data Mine basis (MZVs, convergent: s1 ≥ 2; no alternating sums).
Expr zeta_sv_value(Context* ctx, const ZetaWord& w, const std::string& even_basis = "pi");
// Every zetaSV(s1, ..., sk) call in e replaced by its value in MZVs, expanded.
Expr zeta_sv_expand(const Expr& e, const std::string& even_basis = "pi");
// e (a polynomial in MZVs, other u-free factors as coefficients) written in the single-valued basis: a
// polynomial in zetaSV(g) for the odd-weight Data Mine generators g. Raises E_NOT_SINGLE_VALUED when e is
// not in the single-valued subalgebra (for example when it contains pi^2 or zeta(5, 3) alone).
Expr to_zeta_sv(const Expr& e);
// The generators of the single-valued algebra up to weight w: the odd-weight Data Mine generators
// (sv(g) for these, and their products, span the single-valued MZVs).
std::vector<ZetaWord> zeta_sv_generators(int max_weight);
// The f-alphabet image of ζ(w) (for tests and inspection): [(f2 power, odd letters, coefficient)].
std::vector<std::tuple<int, std::vector<int>, Num>> zeta_f_alphabet(const ZetaWord& w, bool via_reduction = true);
// zetaSV(s1, ..., sk) as an expression.
Expr zeta_sv_call(Context* ctx, const ZetaWord& w);
// Whether e (MZVs, weight-0 coefficients) lies in the single-valued subalgebra.
bool is_single_valued(const Expr& e);

// ---- the motivic structure (Brown, "Mixed Tate motives over Z", arXiv:1102.1312; "On the decomposition of
// motivic multiple zeta values", arXiv:1102.1310). Inputs are polynomials in MZVs whose coefficients may contain
// weight-0 symbols; they are read in the Data Mine basis.
//
// The infinitesimal coaction D_r, r odd >= 3: D_r(e) = Σ_h h ⊗ X_h over the weight-r Data Mine generators h
// (a basis of the Lie coalgebra L_r = indecomposables modulo ζ(2)); result [(h as an MZV, X_h)].
std::vector<std::pair<Expr, Expr>> zeta_coaction(const Expr& e, int r);
// Brown's derivation ∂_r ("the derivative with respect to ζ(r)"): the ζ(r) component of D_r, an MZV
// expression of weight (weight - r). Canonical for r <= 9; from r = 11 on it depends on the basis of L_r
// (here: the Data Mine generators).
Expr zeta_derivative(const Expr& e, int r);
// The f-alphabet image φ(e): Σ c f2^k fWord(a1, ..., an) (the symbol f2, letters odd >= 3), with
// φ(ζ(2n+1)) = fWord(2n+1), φ(ζ(2)) = f2 and the pure f2 term of even-weight generators chosen 0.
Expr zeta_f_alphabet_expr(const Expr& e);
// φ^-1: an expression in f2 and fWord(...) back to MZVs.
Expr from_f_alphabet(const Expr& f);

}  // namespace wolfsymb
