// Reduction of multiple zeta values to a basis (ETA-1 §3.7).
//
// For every weight w the convergent words (s1 >= 2) are related by
//  - the double shuffle relations  ζ(a) * ζ(b) (stuffle) = ζ(a) ш ζ(b) (shuffle of
//    the iterated-integral words x0^(s1-1) x1 ... x0^(sk-1) x1) for convergent a, b
//    with |a| + |b| = w;
//  - Hoffman's relation  st((1), b) - ш(x1, b) = 0 (the divergent word (1, b) cancels);
//  - duality  ζ(w) = ζ(dual w)  (reverse the binary word and swap x0 <-> x1).
// These are row-reduced modulo several word-size primes with a column order that
// keeps (i) products of generators of lower weight and (ii) preferred new
// irreducibles (lowest depth, odd entries, larger first entries, as in the MZV
// Data Mine: ζ(3), ζ(5), ζ(5,3), ζ(7,3), ζ(5,3,3), ...) as the basis; rational
// coefficients come from CRT and rational reconstruction, confirmed at an extra
// prime. The number of generators per weight is checked against the dimension
// conjecture d_w (Zagier; Brown proved d_w is an upper bound for the true
// dimension, so every relation used is a theorem and only completeness relies on
// the conjecture). Results are cached per weight.
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"
#include "num/num.hpp"

namespace wolfsymb {

using ZetaWord = std::vector<int>;

struct ZetaTerm {
    std::vector<int> gens;  // indices into zeta_generators(), sorted (a product); empty = 1
    Num coeff;
};

// Level 1: MZVs; level 2: Euler sums (alternating, negative indices), with the
// same relations at level 2 (stuffle with signs multiplying, shuffle over the
// alphabet {0, 1, -1}, the regularisation relation) plus the doubling relations
// sum_σ ζ(s; σ) = 2^(k - |s|) ζ(s), checked against the Broadhurst–Deligne
// dimensions F_(w+1). MZV words are preferred as basis elements at level 2.
//
// The generators found so far (computes weights up to max_weight as needed).
const std::vector<ZetaWord>& zeta_generators(int max_weight, int level = 1);
// ζ(w) as a polynomial in the generators of the level (2 if w is alternating).
std::vector<ZetaTerm> zeta_reduce_word(const ZetaWord& w, int level = 1);
// Every mzv(...) and zeta(s) (integer s >= 2) in e replaced by its reduction and
// the result expanded (in the Euler-sum basis if any alternating sum occurs;
// ζ(-1) = -log 2). even_basis "pi" writes ζ(2) as pi^2/6, "zeta" keeps zeta(2).
Expr zeta_reduce(const Expr& e, const std::string& even_basis = "pi");
// Zagier's conjectured dimension of the weight-w space (d_0 = 1, d_1 = 0, d_2 = 1, d_w = d_{w-2} + d_{w-3}).
long zeta_dimension(int w);

constexpr int kMaxEulerWeight = 8;
constexpr int kMaxZetaWeight = 14;  // dense elimination; a sparse path will lift this

}  // namespace wolfsymb
