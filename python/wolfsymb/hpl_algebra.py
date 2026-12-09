"""Harmonic polylogarithms: algebra, values at 1, argument transformations, series, and single-valued HPLs
(C++: cpp/polylog/hplalg).

HPLs are the head hpl(x, a1, ..., an) = H(a1, ..., an; x) of Remiddi and Vermaseren (letters -1, 0, 1; a1 outermost,
dH(a w; x)/dx = f_a(x) H(w; x), f_0 = 1/x, f_1 = 1/(1 - x), f_-1 = 1/(1 + x)).

>>> from wolfsymb import parse, symbols
>>> from wolfsymb.hpl_algebra import *
>>> x, z = symbols("x z")
>>> shuffle_expand(parse("hpl(x, 0)*hpl(x, 0, 1)"))     # 2 hpl(x, 0, 0, 1) + hpl(x, 0, 1, 0)
>>> at_one([0, 1, 0])                                   # -2 zeta(3)
>>> transform([1, 0], x, "1-x")                         # hpl(x, 0, 1) - zeta(2)
>>> series([0, 1], x, 3)                                # x + x^2/4 + x^3/9
>>> svhpl([0, 1], z)                                    # hpl(z,0,1) + hpl(conj z,1,0) + log(z) hpl(conj z,1)

Single-valued HPLs follow F. Brown (C. R. Acad. Sci. Paris 338 (2004) 527) in the conventions of Dixon, Duhr and
Pennington (arXiv:1207.0186): L(z) = L_X(z) ~L_Y(conj z), with y1 fixed by the Drinfeld associator. They are real
analytic and single-valued on C minus {0, 1}, and satisfy d/dz L(a w; z) = f_a(z) L(w; z).
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["shuffle_expand", "at_one", "transform", "series", "svhpl"]


def shuffle_expand(expr):
    """Products of HPLs with the same argument as linear combinations of HPLs (H_u H_v = sum over u ш v), including
    the weight-1 ones the head evaluates to logs (log x, log(1 - x), log(1 + x)) when they multiply an HPL."""
    return _core.hpl_shuffle_expand(_as_expr(expr))


def at_one(word):
    """H(word; 1) in MZVs and alternating Euler sums, shuffle-regularised (H(0; 1) = H(1; 1) = 0)."""
    return _core.hpl_at_one([int(a) for a in word])


def transform(word, x, kind: str):
    """H(word; f(x)) as HPLs of x with MZV constants, for kind "1-x" (letters 0, 1), "-x", or "(1-x)/(1+x)"."""
    return _core.hpl_transform([int(a) for a in word], _as_expr(x), str(kind))


def series(word, x, order: int):
    """The expansion of H(word; x) at x = 0 through x^order, with powers of log(x) (exact rational coefficients)."""
    return _core.hpl_series([int(a) for a in word], _as_expr(x), int(order))


def svhpl(word, z):
    """Brown's single-valued HPL L(word; z) (letters 0, 1) as a sum of hpl(z, u) hpl(conjugate(z), v) with MZV
    coefficients."""
    return _core.svhpl([int(a) for a in word], _as_expr(z))
