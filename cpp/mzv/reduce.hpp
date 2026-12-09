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

#include <map>
#include <string>
#include <utility>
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
// The default maximum MZV weight. The runtime cap (zeta_max_weight) starts here, or at
// $WOLFSYMB_MAX_ZETA_WEIGHT, and can be raised up to kHardMaxZetaWeight; it is the only
// source of the cap for the Python and Mathematica layers.
constexpr int kMaxZetaWeight = 20;
constexpr int kHardMaxZetaWeight = 30;
int zeta_max_weight();
void set_zeta_max_weight(int w);  // 2 <= w <= kHardMaxZetaWeight

// Table builds. Weights >= 10 are read from the disk cache ($WOLFSYMB_CACHE_DIR, else ~/.cache/wolfsymb),
// written once per machine. When builds are disallowed, a request that needs a table that is neither loaded
// nor on disk throws E_ETA_TABLES instead of starting a build (minutes to hours from weight 17).
void set_zeta_table_builds(bool allowed);
bool zeta_table_builds();
bool zeta_tables_cached(int w);  // every weight <= w is loaded, on disk, or below 10
std::string zeta_table_path(int w);  // the cache file of weight w ("" when caching is off)

// Counters of the MZV layer (reductions, table loads and builds with their seconds, refusals by code,
// the build in progress); keys are stable. zeta_stats_reset() clears the counters.
std::vector<std::pair<std::string, double>> zeta_stats();
void zeta_stats_reset();
void zeta_stats_count(const std::string& key, double by = 1);  // other layers add their own counters

// Regularisation of a divergent word (s1 = 1, the largest summation index) as a polynomial in T:
// result[k] = {convergent word: coefficient} multiplies T^k.
//   "stuffle": the harmonic regularisation, ζ(1) = T, with T = γ_E equivalent to dropping log N from the
//              truncated sums (the eta convention: η_1(i) = -i γ_E);
//   "shuffle": the iterated-integral regularisation, ζ(1) = T (T = 0 is the usual choice).
std::vector<std::map<ZetaWord, Num>> zeta_regularize(const ZetaWord& w, const std::string& scheme);
// zeta_reduce in which divergent mzv(1, ...) and zeta(1) are regularised by `scheme` with ζ(1) = T.
Expr zeta_reduce_regularized(const Expr& e, const std::string& scheme, const Expr& T,
                             const std::string& even_basis = "pi");

}  // namespace wolfsymb
