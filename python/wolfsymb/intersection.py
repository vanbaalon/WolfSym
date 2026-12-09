"""Intersection numbers of twisted cocycles (univariate) for Feynman integrals (C++: cpp/intersection).

A twist u(z) = prod P_i(z)^gamma_i, omega = d log u; left forms in H^1(nabla_omega), right (dual) forms in
H^1(nabla_-omega). The intersection number (Cho–Matsumoto; normalisation of Mastrolia–Mizera, arXiv:1810.03818,
without 2 pi i) is a sum of residues at the poles of omega and at infinity of psi phi_R with nabla_omega psi = phi_L.
Forms are given by their coefficient of dz.

>>> from wolfsymb import symbols
>>> from wolfsymb.intersection import *
>>> z, a, b = symbols("z a b")
>>> w = twisted_dlog(z**a * (z - 1)**b, z)                       # a/z + b/(z - 1)
>>> intersection_number(w, 1/z, 1/z, z)                          # b/(a (a + b))
>>> decompose(w, 1/(z - 1), [1/z], [1/z], z)                     # [-a/b]: dz/(z-1) = -(a/b) dz/z
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["twisted_dlog", "intersection_number", "intersection_matrix", "decompose", "connection_matrix",
           "count_masters"]


def twisted_dlog(u, z):
    """omega = d log u / dz for a twist u (a product of powers)."""
    return _core.twisted_dlog(_as_expr(u), _as_expr(z))


def intersection_number(omega, phi_left, phi_right, z):
    """<phi_left | phi_right> for the twist with d log u = omega dz (forms by their dz coefficients)."""
    return _core.intersection_number(_as_expr(omega), _as_expr(phi_left), _as_expr(phi_right), _as_expr(z))


def intersection_matrix(omega, left, right, z) -> list:
    """C_ij = <e_i | h_j>."""
    return _core.intersection_matrix(_as_expr(omega), [_as_expr(e) for e in left], [_as_expr(h) for h in right],
                                     _as_expr(z))


def decompose(omega, phi, left, right, z) -> list:
    """The coefficients c with phi = sum c_i e_i in twisted cohomology (master decomposition): c = <phi|h> C^-1."""
    return _core.intersection_decompose(_as_expr(omega), _as_expr(phi), [_as_expr(e) for e in left],
                                        [_as_expr(h) for h in right], _as_expr(z))


def connection_matrix(u, left, right, z, x) -> list:
    """Omega with d/dx e_i = sum_j Omega_ij e_j for the twist u(z, x): Omega = <(d_x + omega_x) e | h> C^-1."""
    return _core.intersection_connection(_as_expr(u), [_as_expr(e) for e in left], [_as_expr(h) for h in right],
                                         _as_expr(z), _as_expr(x))


def count_masters(omega, z) -> int:
    """The number of master integrals (dimension of the twisted cohomology): solutions of omega = 0."""
    return _core.intersection_critical_points(_as_expr(omega), _as_expr(z))
