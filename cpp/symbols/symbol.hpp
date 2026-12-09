// Symbol calculus for multiple polylogarithms (the "symbol" of Goncharov, Spradlin, Vergu, Volovich; Duhr, Gangl,
// Rhodes) and spaces of integrable symbols (the function-space bootstrap).
//
// Conventions (Duhr, arXiv:1411.7538): S(F) = Δ_{1,...,1}(F) modulo iπ; the first entry carries the branch cuts,
// the last entry the derivative: if dF = Σ_a F_a dlog a then S(F) = Σ_a S(F_a) ⊗ a. Entries are multiplicative:
// a ⊗ (bc) = a ⊗ b + a ⊗ c, letters are irreducible polynomials (sign normalised: positive constant term when there
// is one, else positive leading coefficient), torsion (±1) is dropped, and rational constants are dropped too
// unless keep_constants (then they factor into primes, as in PolyLogTools). The symbol of every MZV and of π is 0.
//
// Expressions: a symbol is written Σ c SB(l1, ..., ln) (the head SB, as the Mathematica packages do).
// Supported functions: log, polyLog(n, x), mpl(y, a1, ..., an) = G(a1, ..., an; y), hpl(x, a1, ..., an) (letters
// -1, 0, 1), their products and sums with rational and transcendental-constant coefficients.
//
// Integrable spaces (Mitev–Zhang, SymBuild, arXiv:1809.05101): H_1 = the allowed first entries; H_k is the kernel of
// the integrability condition on the last two entries of H_(k-1) ⊗ A; dlog a ∧ dlog b is sampled at random points
// modulo a 62-bit prime and the kernels are computed with FLINT nmod matrices (dimensions are exact with probability
// close to 1; a second prime confirms them).
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {
namespace symbols {

// The symbol of e as Σ c SB(l1, ..., ln).
Expr symbol_of(const Expr& e, bool keep_constants = false);
// The distinct letters of a symbol expression.
std::vector<Expr> alphabet(const Expr& sym);
// The positions p (0-based) where the integrability condition on entries (p, p+1) fails; empty when integrable.
std::vector<int> integrability_failures(const Expr& sym);
// The symbol of ∂F/∂x: Σ c (∂_x log l_n) SB(l1, ..., l_(n-1)) (coefficients rational in the variables).
Expr symbol_derivative(const Expr& sym, const Expr& x);
// Δ_(n-1,1): [(last letter, symbol of weight n - 1)].
std::vector<std::pair<Expr, Expr>> last_entries(const Expr& sym);
// The shuffle product of two symbols.
Expr symbol_shuffle(const Expr& a, const Expr& b);
// Dimensions of the spaces of integrable symbols of weight 1..max_weight with letters `letters` (rational functions,
// multiplicatively independent) and first entries restricted to `first_entries` (all letters when empty).
std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight,
                                        const std::vector<Expr>& first_entries = {});
// SB(l1, ..., ln) as an expression.
Expr sb(Context* ctx, const std::vector<Expr>& letters);

}  // namespace symbols
}  // namespace wolfsymb
