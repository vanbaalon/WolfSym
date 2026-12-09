"""Differential equations for Feynman integrals, d/dx I = A(x, eps) I (C++: cpp/de).

Matrices are lists of rows of expressions.

>>> from wolfsymb import symbols
>>> from wolfsymb.feynman_de import *
>>> x, eps = symbols("x eps")
>>> A = [[-eps/x, 0, 0], [0, 0, 0], [-2*eps/x + 2*eps/(1 + x), 2*eps/(1 + x), -eps/x + eps/(1 + x)]]   # one-loop box
>>> is_fuchsian(A, x), is_epsilon_form(A, eps)        # (True, True)
>>> solve_canonical([[eps/(x - 1)]], x, eps, [[1], [0], [0]], 2)   # [1 + eps G(1; x) + eps^2 G(1, 1; x)]

Methods: gauge transformations; singular points with Poincare rank and residues; the constant eps-factorising gauge
of Lee's algorithm (arXiv:1411.0911); canonical solutions as Goncharov polylogarithms order by order in eps (Henn,
arXiv:1304.1806). Lee's balance transformations (making a system Fuchsian, normalising eigenvalues) are not yet
implemented.
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["gauge_transform", "singular_points", "is_fuchsian", "is_epsilon_form", "epsilon_factor", "solve_canonical"]


def _mat(A):
    return [[_as_expr(e) for e in row] for row in A]


def gauge_transform(A, T, x):
    """A' = T^-1 A T - T^-1 dT/dx: the system for J = T^-1 I."""
    return _core.de_gauge_transform(_mat(A), _mat(T), _as_expr(x))


def singular_points(A, x) -> list:
    """[(point or "infinity", Poincare rank, residue matrix)] for the finite poles (rational in the parameters)
    and infinity (local coordinate 1/x)."""
    return list(_core.de_singular_points(_mat(A), _as_expr(x)))


def is_fuchsian(A, x) -> bool:
    """Only simple poles, infinity included."""
    return _core.de_is_fuchsian(_mat(A), _as_expr(x))


def is_epsilon_form(A, eps) -> bool:
    """A = eps S(x) with S free of eps."""
    return _core.de_is_epsilon_form(_mat(A), _as_expr(eps))


def epsilon_factor(A, x, eps):
    """A constant gauge T(eps) with T^-1 A T = eps S(x), for a Fuchsian system with normalised eigenvalues (Lee's
    step: A_k(eps) T = (eps/mu) T A_k(mu)); raises when none exists."""
    return _core.de_epsilon_factor(_mat(A), _as_expr(x), _as_expr(eps))


def solve_canonical(A, x, eps, boundary, order: int) -> list:
    """The solution of a canonical (eps-form, d log) system through eps^order as Goncharov polylogarithms
    G(x_w1, ..., x_wj; x) = mpl(x, ...); boundary[k] is the regularised value of the eps^k component at x = 0."""
    return list(_core.de_solve_canonical(_mat(A), _as_expr(x), _as_expr(eps), _mat(boundary), int(order)))
