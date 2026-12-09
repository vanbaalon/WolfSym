"""Differential equations for Feynman integrals, d/dx I = A(x, eps) I (C++: cpp/de).

Matrices are lists of rows of expressions.

>>> from wolfsymb import symbols
>>> from wolfsymb.feynman_de import *
>>> x, eps = symbols("x eps")
>>> A = [[-eps/x, 0, 0], [0, 0, 0], [-2*eps/x + 2*eps/(1 + x), 2*eps/(1 + x), -eps/x + eps/(1 + x)]]   # one-loop box
>>> is_fuchsian(A, x), is_epsilon_form(A, eps)        # (True, True)
>>> solve_canonical([[eps/(x - 1)]], x, eps, [[1], [0], [0]], 2)   # [1 + eps G(1; x) + eps^2 G(1, 1; x)]

Methods: gauge transformations; singular points with Poincare rank and residues; Lee's algorithm (arXiv:1411.0911,
as in Fuchsia, arXiv:1701.04269): balances that make a system Fuchsian and normalise its residue eigenvalues, and the
constant eps-factorising gauge; canonical solutions as Goncharov polylogarithms order by order in eps (Henn,
arXiv:1304.1806).

>>> A2, T = epsilon_form(gauge_transform(A, [[x, 0, 0], [1/x, 1, 0], [0, 0, 1]], x), x, eps)   # back to eps-form
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["gauge_transform", "singular_points", "is_fuchsian", "is_epsilon_form", "epsilon_factor", "solve_canonical",
           "balance", "fuchsify", "normalize", "epsilon_form", "block_triangular", "transport"]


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


def _point(p):
    if p is None or (isinstance(p, str) and p.lower() in ("oo", "inf", "infinity")):
        return _as_expr(0), True
    return _as_expr(p), False


def balance(P, x1, x2, x):
    """The balance (1 - P) + k(x) P, k = (x - x2)/(x - x1), for a projector P (x1 or x2 may be "infinity"); it shifts
    the residue eigenvalue of Im P by +1 at x1 and of the dual direction by -1 at x2."""
    a, b = _point(x1), _point(x2)
    return _core.de_balance(_mat(P), a[0], a[1], b[0], b[1], _as_expr(x))


def fuchsify(A, x):
    """(A', T) with A' = gauge_transform(A, T, x) Fuchsian at every point, by Lee's rank-one balances."""
    return tuple(_core.de_fuchsify(_mat(A), _as_expr(x)))


def normalize(A, x, eps):
    """(A', T) for a Fuchsian A: every residue eigenvalue in [-1/2, 1/2) at eps = 0 (balances between points)."""
    return tuple(_core.de_normalize(_mat(A), _as_expr(x), _as_expr(eps)))


def epsilon_form(A, x, eps):
    """(A', T) with A' = eps S(x) in d log form: fuchsify, normalize, then the constant eps-factorising gauge. A
    block-triangular system is reduced block by block (diagonal blocks, then off-diagonal blocks Fuchsian)."""
    return tuple(_core.de_epsilon_form(_mat(A), _as_expr(x), _as_expr(eps)))


def block_triangular(A):
    """(P, sizes): a permutation matrix P with gauge_transform(A, P, x) block-lower-triangular (the finest such
    blocks, from the dependency graph), and the block sizes in order."""
    P, sizes = _core.de_block_triangular(_mat(A))
    return P, list(sizes)


def transport(A, x, path, initial=None, digits: int = 30, values=None):
    """Certified numerical transport of dI/dx = A(x) I along a polygonal path (a list of points; with several
    variables, A and x are lists and each point a list of coordinates). values: substitutions for eps and other
    parameters (they must be numeric). Returns T (or T @ initial) as a list of rows of CBall."""
    from .api import substitute
    from .hypergeom.continuation import CBall
    multi = isinstance(x, (list, tuple))
    mats = list(A) if multi else [A]
    xs = list(x) if multi else [x]
    if values:
        mats = [[[substitute(_as_expr(e), values) for e in row] for row in m] for m in mats]
    pts = [[_as_expr(c) for c in (p if multi else [p])] for p in path]
    init = [] if initial is None else _mat(initial)
    r = _core.de_transport([_mat(m) for m in mats], [_as_expr(v) for v in xs], pts, init, int(digits))
    rows, cols = r["rows"], r["cols"]
    return [[CBall.from_dump(r["dump"][i * cols + j]) for j in range(cols)] for i in range(rows)]
