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
// Constraints on spaces of integrable symbols (letters given as expressions among the alphabet):
//  first_entries       allowed first entries (branch cuts; all letters when empty);
//  last_entries        allowed final entries (applied at each reported weight, not inherited by lower weights);
//  initial_forbidden   pairs (a, b) never the first two entries a ⊗ b (Steinmann relations: vanishing double
//                      discontinuities in overlapping channels; Caron-Huot, Dixon, McLeod, von Hippel 1609.00669);
//  adjacent_forbidden  pairs (a, b) never adjacent as ... ⊗ a ⊗ b ⊗ ... anywhere (extended Steinmann / cluster
//                      adjacency: Drummond, Foster, Gürdoğan 1710.10953).
// Forbidding a pair sets its coefficient to zero in the given letter basis, so the constraint depends on that basis.
struct SymbolConstraints {
    std::vector<Expr> first_entries, last_entries;
    std::vector<std::pair<Expr, Expr>> initial_forbidden, adjacent_forbidden;
};

// Dimensions of the spaces of integrable symbols of weight 1..max_weight with letters `letters` (rational functions,
// multiplicatively independent) and first entries restricted to `first_entries` (all letters when empty).
std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight,
                                        const std::vector<Expr>& first_entries = {});
std::vector<long> integrable_dimensions(const std::vector<Expr>& letters, int max_weight, const SymbolConstraints& c);
// An exact basis of the integrable symbols of the given weight subject to the constraints, as Σ c SB(...) with
// rational c. The spaces are built mod 62-bit primes in the coproduct-tensor representation (each weight in RREF
// over the previous one, as in SymBuild) and lifted to Q by Chinese remaindering and rational reconstruction until
// stable; the result is the canonical (RREF) basis, expanded to words. Throws when the expansion has more than
// max_terms words.
std::vector<Expr> integrable_basis(const std::vector<Expr>& letters, int weight, const SymbolConstraints& c = {},
                                   size_t max_terms = 2000000);
// A function whose symbol is `sym` (modulo functions with vanishing symbol: MZVs, π, rational constants), as a
// polynomial in multiple polylogarithms mpl(x, a1, ..., an) = G(a1, ..., an; x) in the fibration basis of the
// variable order vars = {x1, x2, ...}: G's in x1 with arguments depending on x2, ..., then G's in x2, and so on
// (PolyLogTools' FiberSymbol, Duhr–Dulat 1904.07279 §8.5; HyperInt, Panzer 1403.3385). Recursively, the part of the
// symbol with last entry l = p (x - a) lifts to ∫_0^x F_l dt/(t - a), which appends a to the G word; what is left is
// independent of x and is lifted in the next variable. Throws when the symbol is not integrable or a letter is not
// linear in the current variable (the alphabet is not linearly reducible in that order).
Expr lift_symbol(const Expr& sym, const std::vector<Expr>& vars);
// The coaction Δ(F) = Σ c CT(F1, F2) on multiple polylogarithms (Goncharov's formula for I(a0; a1..an; a(n+1)),
// Duhr 1203.0454): the first entry is the full function, the second is taken modulo iπ (π and even zetas there
// vanish); Δ(log z) = log z ⊗ 1 + 1 ⊗ log z, Δ(π) = π ⊗ 1, Δ(ζ(2k+1)) = ζ ⊗ 1 + 1 ⊗ ζ. Endpoint divergences are
// shuffle-regularised (G(z; z) = 0, G(w; 0) = 0). right_weight >= 0 keeps the component Δ_(n-k, k) with second
// entries of weight k (k = 1: the last entries as functions). Inputs: log, polyLog, mpl, hpl, zeta(n), π, products
// and sums with rational-function coefficients.
Expr coaction(const Expr& F, int right_weight = -1);
// SB(l1, ..., ln) as an expression.
Expr sb(Context* ctx, const std::vector<Expr>& letters);

// The Lie coalgebra of symbols (cobracket.cpp; PolyLogTools §7): the product projector Pi = rho/n (kills
// products), the antipode (-1)^n (an..a1), the cobracket component delta_{p,n-p} (p <= n - p) as
// sum c CT(SB(left), SB(right)), and the p in 2..n/2 with delta_{p,n-p} != 0 (empty: expressible through classical
// polylogarithms Li_n and products, a theorem at weight 4 and conjectured beyond).
Expr symbol_product_projector(const Expr& sym);
Expr symbol_antipode(const Expr& sym);
Expr symbol_cobracket(const Expr& sym, int p);
std::vector<int> nonclassical_components(const Expr& sym);
// The coproduct component Delta_{n1, ..., nk}(F) (PolyLogTools eq. (24): (Delta_{n1..n(k-1)} ⊗ id) Delta_{n - nk, nk}) as
// sum c CT(f1, ..., fk), fi of weight ni.
Expr coproduct_component(const Expr& F, const std::vector<int>& parts);

}  // namespace symbols
}  // namespace wolfsymb
