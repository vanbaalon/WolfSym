"""Feynman graphs in parametric form, after HyperInt (E. Panzer, arXiv:1403.3385) and Bogner-Weinzierl
(arXiv:1002.3458): graph polynomials from edge lists, and Brown's polynomial reduction for linear reducibility
(C++: cpp/feynman/graph.hpp).

>>> from wolfsymb.feynman_graph import *
>>> box = [(1, 2), (2, 3), (3, 4), (4, 1)]
>>> graph_polynomial(box)                       # x1 + x2 + x3 + x4
>>> second_polynomial(box, momenta={1: "p1", 2: "p2", 3: "p3", 4: "p4"},
...                   kinematics={"p1^2": 0, "p2^2": 0, "p3^2": 0, "p1*p2": "s/2", ...})
>>> linear_reducible_orders([graph_polynomial(box), ...], ["x1", "x2", "x3"])

Vertices are numbered from 1; edge e carries the Schwinger parameter x_e (default symbols x1, x2, ...).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse, symbol

__all__ = ["graph_polynomial", "second_polynomial", "forest_polynomial", "polynomial_reduction",
           "linear_reducible_orders", "is_linearly_reducible"]


def _edges(edges):
    return [(int(u), int(v)) for u, v in edges]


def _x(edges, x):
    if x is None:
        return [symbol(f"x{i + 1}") for i in range(len(edges))]
    return [_as_expr(parse(v) if isinstance(v, str) else v) for v in x]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def graph_polynomial(edges, x=None):
    """psi = sum over spanning trees T of prod_{e not in T} x_e (the first Symanzik polynomial)."""
    return _core.graph_polynomial(_edges(edges), _x(edges, x))


def second_polynomial(edges, x=None, momenta=None, kinematics=None, masses=None):
    """phi = sum over spanning 2-forests (T1, T2) of q(T1)^2 prod_{e not in F} x_e + psi sum_e x_e m_e^2, Euclidean
    signs as HyperInt's secondPolynomial. momenta: {vertex: momentum}; kinematics: {product: value} for the
    products p_i*p_j, p_i^2 (others stay symbolic); masses: one per edge."""
    mom = [(int(v), _e(p)) for v, p in (momenta or {}).items()]
    kin = [(_e(k), _e(v)) for k, v in (kinematics or {}).items()]
    ms = [_e(m) for m in masses] if masses else []
    return _core.second_polynomial(_edges(edges), _x(edges, x), mom, kin, ms)


def forest_polynomial(edges, parts, x=None):
    """The spanning forest polynomial Phi^P (Brown-Yeats): forests with one tree per part of P, each tree
    containing exactly its part, weighted by prod_{e not in F} x_e."""
    return _core.forest_polynomial(_edges(edges), _x(edges, x), [[int(v) for v in P] for P in parts])


def polynomial_reduction(polys, variables, fubini: bool = True, max_size: int = -1) -> dict:
    """Brown's polynomial reduction: {tuple of eliminated variables: list of polynomials, or None when no
    variable of the set can be eliminated linearly}. fubini=True: every subset (up to max_size), the Fubini
    intersection over the last variable; fubini=False: the prefixes of `variables` in that order."""
    out = {}
    for vs, ok, ps in _core.polynomial_reduction([_e(p) for p in polys], [_e(v) for v in variables], fubini, max_size):
        out[tuple(vs)] = list(ps) if ok else None
    return out


def linear_reducible_orders(polys, variables, limit: int = 1) -> list:
    """Integration orders of all variables in which every reduction step is linear (Fubini reduction), at most
    limit of them (0: all). An empty list: no such order (the integrand may still be reducible after a change of
    variables, or the reduction contains spurious polynomials)."""
    return [list(o) for o in _core.linear_reducible_orders([_e(p) for p in polys], [_e(v) for v in variables], int(limit))]


def is_linearly_reducible(polys, variables) -> bool:
    """Whether some order of the variables is linearly reducible."""
    return bool(linear_reducible_orders(polys, variables, 1))
