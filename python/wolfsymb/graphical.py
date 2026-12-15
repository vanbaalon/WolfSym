"""Graphical functions in four dimensions and phi^4 periods (C++: cpp/feynman/graphical), after O. Schnetz,
"Graphical functions and single-valued multiple polylogarithms" (arXiv:1302.6445).

>>> from wolfsymb.graphical import *
>>> graphical_function([("v", "0"), ("v", "1"), ("v", "z")])     # the star: the one-loop triangle
>>> phi4_period([(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])   # 6 zeta(3)

An edge (u, v) is the propagator 1/(x_u - x_v)^2, each internal vertex is integrated with d^4x/pi^2, and the external
vertices sit at x_0 = 0, |x_1| = 1 and x_z with (x_z)^2 = z zbar, (x_z - x_1)^2 = (z - 1)(zbar - 1). Results are in
svmpl(z, w) with letters 0, 1 over rational functions of z and zbar.
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, parse, substitute

__all__ = ["graphical_function", "graphical_append", "phi4_period"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def _zbar(z, zbar):
    return substitute(parse("conjugate(z)"), {parse("z"): z}) if zbar is None else _e(zbar)


def graphical_function(edges, z="z", zbar=None):
    """The function of the graph with external vertices 0, 1, "z" (all other labels are internal): external edges, products,
    permutations of 0, 1, z and appended edges. Raises E_NOT_CONSTRUCTIBLE for graphs outside this class and E_DIVERGENT
    for divergent ones."""
    ze = _e(z)
    return _core.graphical_function([(str(u), str(v)) for u, v in edges], ze, _zbar(ze, zbar))


def graphical_append(f, z="z", zbar=None):
    """int d^4x/pi^2 f(x)/(x - z)^2: one edge appended at z. f(z, zbar) = f(zbar, z)."""
    ze = _e(z)
    return _core.graphical_append(_e(f), ze, _zbar(ze, zbar))


def phi4_period(edges):
    """The period of a primitive phi^4 graph, a list of edges (u, v) of integer vertices: the graph itself (it is completed
    to a 4-regular one) or its completion."""
    return _core.phi4_period([(int(u), int(v)) for u, v in edges])
