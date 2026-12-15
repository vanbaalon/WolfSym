// Tools on multiple polylogarithms G(a1, ..., an; z) = mpl(z, a1, ..., an) and HPLs, after PolyLogTools
// (C. Duhr, F. Dulat, arXiv:1904.07279, §3-4):
//  - lyndon_decompose: every G (HPL) as a polynomial, under the shuffle product, in G (HPL) of Lyndon words
//    (Radford's theorem: the Lyndon words freely generate the shuffle algebra); letters ordered by `order`
//    (default for HPLs 0 < 1 < -1, as PolyLogTools; for G the order of first appearance);
//  - extract_zeros: trailing zeros G(w, 0^k; z) shuffled out into powers of log z (G(0; z) = log z);
//  - to_classical: G(a^n; z) = log(1 - z/a)^n/n!, G(0^(n-1), a; z) = -Li_n(z/a) (PolyLogTools eq. (3)), the same
//    for HPLs through H = (-1)^#(+1) G.
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

Expr lyndon_decompose(const Expr& e, const std::vector<Expr>& order = {});
Expr extract_zeros(const Expr& e);
Expr to_classical_polylogs(const Expr& e);
// Lyndon words: whether w is one, and the Lyndon factorisation (non-increasing) of w (integer letters)
bool is_lyndon(const std::vector<int>& w);
std::vector<std::vector<int>> lyndon_factorization(const std::vector<int>& w);

}  // namespace wolfsymb
