// Analytically regularised parametric integrals int_(0,oo)^n prod_i P_i(x)^(a_i + b_i eps) d^n x:
// the divergent scalings (E. Panzer, "On hyperlogarithms and Feynman integrals with divergences and many scales",
// JHEP 03 (2014) 071, arXiv:1401.4361; HyperInt findDivergences) and their removal by partial integration
// (HyperInt dimregPartial/dimregAll), which leaves convergent integrals times explicit poles in eps.
//
// A scaling s in {-1, 0, 1}^n (s_j = 1: x_j -> 0, s_j = -1: x_j -> oo) with x_j -> lambda^(s_j) x_j has the degree
// omega_s = sum_j s_j + sum_i (a_i + b_i eps) m_i(s), m_i the lowest power of lambda in P_i; it diverges when
// omega_s(eps = 0) <= 0. With E = sum_j s_j x_j d/dx_j, 0 = int (E + sum s_j) f gives
//   int f = -1/omega_s int f sum_i (a_i + b_i eps) (E P_i - m_i P_i)/P_i,
// whose degree in the direction s is larger by at least one. Repeated until no scaling diverges. The scalings cover the
// boundary divergences of polynomials whose Newton polytopes have facet normals in {-1, 0, 1}^n (Symanzik polynomials of
// Euclidean kinematics); any other divergence is found by the integration itself (E_DIVERGENT).
#pragma once

#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::hyperlog {

struct Divergence {
    std::vector<int> scaling;  // per variable: 1 (-> 0), -1 (-> oo), 0
    Expr degree;               // omega_s, linear in eps
};

// The divergent scalings of one product prod P_i^(a_i + b_i eps)
std::vector<Divergence> find_divergences(const Expr& f, const std::vector<Expr>& vars, const Expr& eps);

// f (a sum of products as above) as a sum over terms prefactor(eps) * f'(x, eps) with convergent f'
std::vector<std::pair<Expr, Expr>> dimreg(const Expr& f, const std::vector<Expr>& vars, const Expr& eps);

// The expansion f = sum_k eps^k f_k through eps^K of a convergent f (exponents integer at eps = 0): the f_k are rational
// functions times powers of logs, integrands of hyperlog::integrate.
std::vector<Expr> eps_expand(const Expr& f, const std::vector<Expr>& vars, const Expr& eps, int K);

}  // namespace wolfsymb::hyperlog
