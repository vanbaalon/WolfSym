// Feynman graphs in parametric form, after HyperInt (E. Panzer, arXiv:1403.3385, App. C.4) and Bogner-Weinzierl
// (arXiv:1002.3458): graph polynomials from edge lists and Brown's polynomial reduction (linear reducibility).
//
// A graph is a list of edges (u, v), vertices 1..V; edge e carries the Schwinger parameter x_e.
//   psi = sum over spanning trees T of prod_{e not in T} x_e                       (first Symanzik polynomial)
//   phi = sum over spanning 2-forests (T1, T2) of q(T1)^2 prod_{e not in F} x_e + psi sum_e x_e m_e^2
//         (Euclidean signs, as HyperInt's secondPolynomial; q(T1) = sum of the external momenta at T1's vertices)
//   forest polynomial Phi^P (Brown-Yeats, arXiv:0910.5429) for a partition P of some vertices: the spanning forests
//   with one tree per part, each tree containing exactly its part, weighted by prod_{e not in F} x_e.
//
// Polynomial reduction (F. Brown, arXiv:0804.1660 and arXiv:0910.0114): for a set S linear in x,
//   S_[x] = irreducible factors of {f^x, f_x, f^x g_x - f_x g^x : f, g in S}  (f = f^x x + f_x),
// and the Fubini reduction S_I = intersection over x in I of (S_{I \ x})_[x] (only the x for which S_{I \ x} is
// linear). An order x1, ..., xn is linearly reducible when every S_{x1..x(k-1)} is linear in xk: then integrating
// the variables in that order stays within hyperlogarithms whose letters are zeros of these polynomials.
#pragma once

#include <optional>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::feynman {

using Edge = std::pair<int, int>;

Expr graph_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x);
// momenta: (vertex, momentum expression); kinematics: products of momenta (p1*p2, p1^2) -> values (unlisted
// products stay symbolic); masses: one per edge (empty: massless)
Expr second_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x,
                       const std::vector<std::pair<int, Expr>>& momenta, const std::vector<std::pair<Expr, Expr>>& kinematics,
                       const std::vector<Expr>& masses);
Expr forest_polynomial(const std::vector<Edge>& edges, const std::vector<Expr>& x, const std::vector<std::vector<int>>& parts);

struct ReductionSet {
    std::vector<Expr> vars;   // the variables integrated out (as a set, in the order given)
    bool defined = false;     // false: no variable of the set could be eliminated linearly
    std::vector<Expr> polys;  // the reduced set (irreducible, up to sign)
};
// Every subset of vars up to max_size (all subsets for -1), with the Fubini reduction (fubini = true) or the simple
// reduction along the given order (fubini = false: one set per prefix of vars).
std::vector<ReductionSet> polynomial_reduction(const std::vector<Expr>& polys, const std::vector<Expr>& vars,
                                               bool fubini = true, int max_size = -1);
// Orders of all vars in which every step is linear (Fubini reduction), at most limit of them.
std::vector<std::vector<Expr>> linear_reducible_orders(const std::vector<Expr>& polys, const std::vector<Expr>& vars,
                                                       long limit = 1);

}  // namespace wolfsymb::feynman
