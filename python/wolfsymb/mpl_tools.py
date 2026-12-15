"""Tools on multiple polylogarithms G(a1, ..., an; z) = mpl(z, a1, ..., an) and HPLs, after PolyLogTools
(C. Duhr, F. Dulat, arXiv:1904.07279; C++: cpp/polylog/mpltools.hpp).

>>> from wolfsymb import parse
>>> from wolfsymb.mpl_tools import *
>>> lyndon_decompose(parse("hpl(x, 1, 0)"))        # log(x) hpl(x, 1) - hpl(x, 0, 1)
>>> extract_zeros(parse("mpl(z, a, 0)"))           # log(z) mpl(z, a) - mpl(z, 0, a)
>>> to_classical(parse("mpl(z, 0, 0, a)"))         # -polyLog(3, z/a)
"""

from __future__ import annotations

from . import _core
from .api import _as_expr

__all__ = ["lyndon_decompose", "extract_zeros", "to_classical", "is_lyndon", "lyndon_factorization"]


def lyndon_decompose(expr, order=None):
    """Every G (HPL) of expr as a polynomial, under the shuffle product, in G (HPL) of Lyndon words (Radford).
    order: the letters from smallest to largest (default for HPLs 0 < 1 < -1, as PolyLogTools; for G the order of
    first appearance)."""
    return _core.lyndon_decompose(_as_expr(expr), [_as_expr(a) for a in (order or [])])


def extract_zeros(expr):
    """Trailing zeros of every G (HPL) shuffled out into powers of log z: G(w, 0^k; z) as G without trailing
    zeros."""
    return _core.extract_zeros(_as_expr(expr))


def to_classical(expr):
    """G(a^n; z) -> log(1 - z/a)^n/n! and G(0^(n-1), a; z) -> -polyLog(n, z/a) (and the HPLs of these shapes)."""
    return _core.to_classical_polylogs(_as_expr(expr))


def is_lyndon(word) -> bool:
    """Whether the integer word is a Lyndon word (smaller than all its proper suffixes)."""
    return _core.is_lyndon([int(a) for a in word])


def lyndon_factorization(word) -> list:
    """The Lyndon factorisation w = l1 l2 ... lk, l1 >= l2 >= ... (Duval)."""
    return [tuple(u) for u in _core.lyndon_factorization([int(a) for a in word])]
