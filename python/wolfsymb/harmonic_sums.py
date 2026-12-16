"""Nested harmonic sums S_{a1...ak}(n) for complex n: values, derivatives, and expansions at integers and at infinity
(C++: cpp/polylog/ssum).

sSum(n, a1, ..., ak) = sum over n >= i1 >= i2 >= ... >= ik >= 1 of prod sign(a_j)^i_j / i_j^|a_j| (J. Vermaseren,
hep-ph/9806280). Sums with a negative index have different analytic continuations from the even and from the odd integers
(A. Kotikov, V. Velizhanin, hep-ph/0501274): the heads sSumEven(n, ...) and sSumOdd(n, ...).

>>> from wolfsymb import parse
>>> from wolfsymb.harmonic_sums import *
>>> ssum_series("sSum(n, 2, 1)", "n", -1, 1)                # Laurent expansion at the pole n = -1
>>> ssum_series("sSum(n, -2)", "n", -1, 1, parity="even")   # continued from even n
>>> ssum_series("sSum(n, 2, 1)", "n", "oo", 3)              # powers of 1/n and log n

The heads also work in series, diff, limit and evaluate. Expansions use the Mellin representation in harmonic
polylogarithms (ssum_mellin); their coefficients are multiple zeta values and Euler sums.
"""

from __future__ import annotations

from . import _core
from .api import _as_expr, number, parse, series

__all__ = ["ssum", "ssum_series", "ssum_continue", "ssum_mellin", "ssum_stuffle", "zsum_to_ssum"]


def _e(v):
    return _as_expr(parse(v) if isinstance(v, str) else v)


def ssum(n, *indices, parity: str | None = None):
    """S_{indices}(n); parity "even" or "odd" selects the continuation of a sum with negative indices."""
    if parity not in (None, "even", "odd"):
        raise ValueError('parity must be None, "even" or "odd"')
    head = {None: "sSum", "even": "sSumEven", "odd": "sSumOdd"}[parity]
    n = _e(n)
    return _core.function(head, -1, n.context)(n, *(number(int(a), n.context) for a in indices))


def ssum_continue(expr, n, parity: str = "even"):
    """Every sSum(k n + m, ...) with negative indices replaced by sSumEven/sSumOdd, for n continued from the even or odd
    integers (the parity of k n + m follows from that of n)."""
    return _core.ssum_continue(_e(expr), _e(n), parity)


def ssum_series(expr, n, point=0, order: int = 3, parity: str = "even"):
    """The expansion of expr (nested sums and any other functions of n) at an integer point, or at "oo", through
    ``order``. Sums with negative indices are continued from the even (default) or odd integers n."""
    n = _e(n)
    from .api import oo
    p = oo if str(point) in ("oo", "inf", "infinity") else _e(point)
    return series(ssum_continue(_core.zsum_to_ssum(_e(expr)), n, parity), n, p, order)


def ssum_mellin(indices, x):
    """(P, M) with S(n) = int_0^1 (x^n - 1)/(x - 1) P(x) dx + int_0^1 ((-x)^n - 1)/(x + 1) M(x) dx, P and M in harmonic
    polylogarithms hpl(x, ...)."""
    return _core.ssum_mellin([int(a) for a in indices], _e(x))


def ssum_stuffle(expr):
    """Products of nested sums with the same argument as linear combinations (quasi-shuffle product)."""
    return _core.ssum_stuffle(_e(expr))


def zsum_to_ssum(expr):
    """zSum (strict inequalities) written in sSum."""
    return _core.zsum_to_ssum(_e(expr))
