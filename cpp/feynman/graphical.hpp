// Graphical functions in four dimensions and phi^4 periods (O. Schnetz, "Graphical functions and single-valued
// multiple polylogarithms", arXiv:1302.6445; M. Borinsky, O. Schnetz, arXiv:2105.05015).
//
// A graph with the external vertices 0, 1, z and internal vertices; an edge (u, v) is the propagator 1/(x_u - x_v)^2,
// every internal vertex is integrated with d^4x/pi^2. With x_0 = 0, x_1 a unit vector and x_z in a plane with it, the
// result is a function f(z) of the complex coordinate of x_z: (x_z)^2 = z zb, (x_z - x_1)^2 = (z - 1)(zb - 1).
//
// Construction: edges between external vertices are factors; components joined only through external vertices
// multiply; the external labels can be permuted (z -> 1 - z, 1/z, z/(z - 1)); and when z hangs on one internal vertex
// by one edge, f solves
//   d/dz d/dzb [(z - zb) f] = -(z - zb) f_old,
// f_old the function of the graph with that edge removed and the internal vertex renamed z. The solution is the
// antisymmetric single-valued double primitive without pure poles at 0, 1 or polynomial growth at infinity. Graphs that
// need a primitive with a pole at z = zb, or are not reached by these steps, raise E_NOT_CONSTRUCTIBLE.
#pragma once

#include <string>
#include <utility>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::feynman {

using GEdge = std::pair<std::string, std::string>;  // vertices "0", "1", "z", and any other names for internal ones

// f(z, zb) in svmpl(z, .) with letters 0, 1 over rational functions of z, zb.
Expr graphical_function(const std::vector<GEdge>& edges, const Expr& z, const Expr& zb);

// int d^4x/pi^2 1/(x - z)^2 f_old(x): one edge appended at z.
Expr graphical_append(const Expr& f_old, const Expr& z, const Expr& zb);

// The period of a primitive logarithmically divergent graph or of its completion (4-regular); a graph with
// more than 4 edges at a vertex is taken as it is:
// the residue int prod_(v != 0, 1) d^4x_v/pi^2 prod 1/(x_u - x_v)^2. All choices of 0, 1, infinity and z are tried.
Expr phi4_period(const std::vector<std::pair<int, int>>& edges);

}  // namespace wolfsymb::feynman
