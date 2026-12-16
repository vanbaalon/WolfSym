// Nested harmonic sums and their analytic continuation to complex argument.
//
//   sSum(n, a1, ..., ak) = S_{a1...ak}(n) = sum_{n >= i1 >= i2 >= ... >= ik >= 1} prod_j sign(a_j)^(i_j) / i_j^|a_j|
// (J. Vermaseren, hep-ph/9806280). With negative indices the continuation from the even and from the odd integers differ
// (A. Kotikov, V. Velizhanin, hep-ph/0501274); they are the heads sSumEven(n, a...) and sSumOdd(n, a...), analytic in n
// up to poles at the negative integers. sSum itself is analytic when all indices are positive.
//
// Everything follows from the Mellin representation in harmonic polylogarithms (E. Remiddi, J. Vermaseren,
// hep-ph/9905237). With f_0 = 1/x, f_s = 1/(x - s), s = +-1, and I(W; x) the iterated integral from x to 1 of the word W
// (first letter nearest x, tangential base point at 1),
//   S(n) = c + sum_j g_j s_j^n int_0^1 x^n f_{s_j}(x) I(W_j; x) dx,
// because i^-m times the representation of the remaining sum is again int x^(i-1) I(0^(m-1) s W; x), and
// sum_{i <= n} s^i x^(i-1) = ((s x)^n - 1)/(x - s). At most k terms occur; c, g_j are Euler sums. Hence
//   - n = 0: x^eps = sum (-eps)^k I(0^k; x), the Taylor coefficients are values at 1 of 0^k ш W;
//   - other integers: S_{a w}(n) - S_{a w}(n - 1) = (+-1)^n n^-|a| S_w(n), poles at n = -1, -2, ...;
//   - n -> oo: x = e^-t and the expansion of the integrand at t = 0, powers of 1/n and of log n + EulerGamma;
//   - d/dn inserts the letter 0, and the result is written in nested sums again;
//   - numerics: the asymptotic expansion after a shift of n to the right.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include <flint/acb.h>

#include "expr/expr.hpp"

namespace wolfsymb {

using SSumIndex = std::vector<int>;

// parity: 0 = sSum, +1 = sSumEven, -1 = sSumOdd (without negative indices all three are sSum).
Expr ssum_call(Context* ctx, const Expr& n, const SSumIndex& a, int parity = 0);

// The coefficient of eps^k in S_a(n0 + eps), n0 any integer; parity is that of n (the value of (-1)^n), ignored without
// negative indices. Euler sums are reduced to a basis through weight 8 (MZVs: the zeta cap), and left as mzv(...) above.
Expr ssum_laurent_coeff(Context* ctx, const SSumIndex& a, long n0, int parity, long k);
// The leading exponent of S_a(n0 + eps) (<= 0 for n0 < 0; coefficients below it vanish).
long ssum_leading(Context* ctx, const SSumIndex& a, long n0, int parity);
// The coefficient of n^-k (log n + EulerGamma)^p for n -> +oo, and the largest p.
Expr ssum_asymptotic_coeff(Context* ctx, const SSumIndex& a, int parity, long k, int p);
int ssum_asymptotic_logs(const SSumIndex& a);

// Every sSum (and zSum) of expr with negative indices, its argument alpha n + beta (integers), replaced by sSumEven or
// sSumOdd, for n continued from the even ("even") or odd ("odd") integers.
Expr ssum_continue(const Expr& e, const Expr& n, const std::string& parity);
// The Mellin representation S(n) = sum_s int_0^1 ((s x)^n - 1)/(x - s) Psi_s(x) dx: the pair (Psi_+, Psi_-) in hpl(x, .).
std::pair<Expr, Expr> ssum_mellin(const SSumIndex& a, const Expr& x);
// zSum -> sSum, and products of nested sums with the same argument as sums (quasi-shuffle).
Expr zsum_to_ssum(const Expr& e);
Expr zsum_partial(const CallNode& c, Context* ctx);  // d/dn zSum(n, ...)
Expr ssum_stuffle(const Expr& e);

// The value at complex z (parity 0 with negative indices: integers z >= 0 only). True: a proved enclosure (z an integer);
// false: the truncation error of the asymptotic expansion is estimated from its last terms.
bool ssum_acb(acb_t out, const SSumIndex& a, int parity, const acb_t z, slong prec);
bool zsum_acb(acb_t out, const CallNode& c, const acb_t z, slong prec);

}  // namespace wolfsymb
