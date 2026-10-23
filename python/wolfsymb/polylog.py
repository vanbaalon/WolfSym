"""Multiple polylogarithms in ball arithmetic: multiple zeta values and
alternating (Euler) sums, harmonic polylogarithms (HPLs) and Goncharov's G.

>>> from wolfsymb import polylog
>>> polylog.mzv(3, 5, 3, digits=40)          # zeta(3, 5, 3)
>>> polylog.euler_sum(-1)                     # sum_n (-1)^n / n = -log 2
>>> polylog.hpl([0, 1], "1/2")                # H(0, 1; 1/2) = Li2(1/2)
>>> polylog.G([1, 2], 3 + 1j, digits=20)      # G(1, 2; 3 + i)

Conventions (docs_external/semantics.md, "Polylogarithms"):

* ``mzv(s1, ..., sk)`` = sum_{n1 > ... > nk >= 1} prod_j sign(s_j)^{n_j} / n_j^{|s_j|};
  a negative index marks an alternating sign in that slot, s1 = 1 diverges.
* ``G(a1, ..., an; y)`` = int_0^y dt/(t - a1) G(a2, ..., an; t), G(0^n; y) = log(y)^n/n!,
  trailing zeros by shuffle regularisation; the path is the straight segment
  from 0 to y, and a letter on it is passed as for y + i*side*0.
* ``H(m; x)`` (letters -1, 0, 1, or Maitre's m-notation) = (-1)^{#(m_j = 1)} G(m; x):
  H(0; x) = log x, H(1; x) = -log(1 - x), H(-1; x) = log(1 + x). For real x > 1
  the default ``side=1`` reads x + i0, the default of Maitre's HPL package.

Inputs may be ints, Fractions, floats and complex numbers (taken at their exact
binary values), mpmath numbers, strings parsed as WolfSymb expressions
("1/3", "exp(I*pi/3)") or expressions. Results are :class:`wolfsymb.Ball`
objects (certified balls printed with ``digits`` digits), or mpmath numbers
with ``output="mpmath"``, or Python complex numbers with ``output="complex"``.
"""

from __future__ import annotations

from fractions import Fraction
from numbers import Integral

from . import _core
from ._core import Expr
from .api import Ball, I, _as_expr, parse

__all__ = [
    "mzv", "euler_sum", "mzv_batch", "mzv_method", "hpl", "hpl_batch", "G", "G_batch",
    "mzv_dual", "mzv_letters", "stuffle", "shuffle", "clear_cache",
]


# --------------------------------------------------------------------- inputs and outputs


def _exact(v) -> Expr:
    """An exact expression for a numerical input."""
    if isinstance(v, Expr):
        return v
    if isinstance(v, bool):
        raise TypeError("polylog: booleans are not numbers")
    if isinstance(v, (Integral, Fraction)):
        return _as_expr(Fraction(v) if not isinstance(v, int) else v)
    if isinstance(v, str):
        return parse(v)
    if isinstance(v, complex):
        return _exact(v.real) + _exact(v.imag) * I
    if isinstance(v, float):
        if v != v or v in (float("inf"), float("-inf")):
            raise ValueError("polylog: the input is not finite")
        return _as_expr(Fraction(v))
    try:  # mpmath numbers, at their exact binary values
        import mpmath

        if isinstance(v, mpmath.mpc):
            return _exact(mpmath.mpf(v.real)) + _exact(mpmath.mpf(v.imag)) * I
        if isinstance(v, mpmath.mpf):
            if not mpmath.isfinite(v):
                raise ValueError("polylog: the input is not finite")
            sign, man, exp, _ = v._mpf_  # (-1)^sign man 2^exp
            return _as_expr((-1) ** sign * Fraction(int(man)) * Fraction(2) ** int(exp))
    except ImportError:
        pass
    if hasattr(v, "__complex__") and not hasattr(v, "__float__"):
        return _exact(complex(v))
    if hasattr(v, "__float__"):
        return _exact(float(v))
    raise TypeError(f"polylog: cannot use {type(v).__name__} as a number")


def _int_word(word, what: str) -> list[int]:
    out = []
    for s in word:
        if isinstance(s, bool) or not isinstance(s, Integral):
            if isinstance(s, Expr):
                s = int(str(s))
            else:
                raise TypeError(f"{what}: indices must be integers")
        out.append(int(s))
    return out


def _result(t, digits: int, output: str):
    re, im, re_d, im_d, rad, certified = t
    if output == "ball":
        return Ball(re, im, rad, re_d, im_d, certified)
    if output == "complex":
        return complex(re_d, im_d)
    if output == "mpmath":
        import mpmath

        with mpmath.workdps(digits + 10):
            if im_d == 0 and not any(ch in "123456789" for ch in im.split("e")[0]):
                return +mpmath.mpf(re)
            return +mpmath.mpc(re, im)
    raise ValueError("output must be 'ball', 'mpmath' or 'complex'")


# --------------------------------------------------------------------- MZVs and Euler sums


_METHODS = {"auto": 0, "holder": 1, "akhilesh": 2}


def mzv(*s, digits: int = 30, output: str = "ball", method: str = "auto"):
    """zeta(s1, ..., sk) = sum_{n1 > ... > nk >= 1} prod_j sign(s_j)^{n_j} / n_j^{|s_j|}.

    A negative index marks an alternating sign in that slot (Euler sums), so
    ``mzv(-1)`` is -log 2 and ``mzv(-2)`` is -pi^2/12. The ball is certified.

    ``method``: "holder" (the Hölder convolution at p = 2, all signed words),
    "akhilesh" (Akhilesh's double tails, positive words), or "auto" (the one
    with the smaller predicted cost; see :func:`mzv_method`).
    """
    return mzv_batch([s], digits=digits, output=output, method=method)[0]


def mzv_method(words, digits: int = 30) -> dict:
    """The evaluator "auto" picks for a batch, with both predicted costs."""
    m, ch, ca = _core.polylog_mzv_choose([_int_word(w, "mzv") for w in words], digits)
    return {"method": {1: "holder", 2: "akhilesh"}[m], "cost_holder": ch, "cost_akhilesh": ca}


def euler_sum(*s, signs=None, digits: int = 30, output: str = "ball"):
    """Alternating sum zeta(s; sigma): either signed indices (as in :func:`mzv`)
    or positive indices with ``signs`` (a sequence of +1/-1, one per index)."""
    if signs is not None:
        s = _int_word(s, "euler_sum")
        if len(signs) != len(s) or any(x < 1 for x in s) or any(g not in (1, -1) for g in signs):
            raise ValueError("euler_sum: positive indices and one sign (+1 or -1) per index")
        s = [x * g for x, g in zip(s, signs)]
    return mzv(*s, digits=digits, output=output)


def mzv_batch(words, digits: int = 30, output: str = "ball", method: str = "auto") -> list:
    """Many MZVs / Euler sums at once; words sharing suffixes share their sums."""
    ws = [_int_word(w, "mzv") for w in words]
    if method not in _METHODS:
        raise ValueError("method must be 'auto', 'holder' or 'akhilesh'")
    return [_result(t, digits, output) for t in _core.polylog_mzv(ws, digits, _METHODS[method])]


# --------------------------------------------------------------------- HPLs and G


def hpl(word, x, digits: int = 30, side: int = 1, output: str = "ball"):
    """H(m1, ..., mk; x) for x anywhere in the complex plane (a-notation with
    letters -1, 0, 1, or Maitre's m-notation). On the cuts the argument is
    read as x + i*side*0."""
    return hpl_batch([word], x, digits=digits, side=side, output=output)[0]


def hpl_batch(words, x, digits: int = 30, side: int = 1, output: str = "ball") -> list:
    """Many HPLs at one argument (shared suffixes are evaluated once)."""
    ws = [_int_word(w, "hpl") for w in words]
    return [_result(t, digits, output) for t in _core.polylog_hpl(ws, _exact(x), digits, side)]


def G(a, y, digits: int = 30, side: int = 1, output: str = "ball"):
    """Goncharov's G(a1, ..., an; y) for complex letters and argument."""
    return G_batch([a], y, digits=digits, side=side, output=output)[0]


def G_batch(words, y, digits: int = 30, side: int = 1, output: str = "ball") -> list:
    """Many G functions at one argument; letters are identified by exact value."""
    ws = [[_exact(a) for a in w] for w in words]
    return [_result(t, digits, output) for t in _core.polylog_G(ws, _exact(y), digits, side)]


def clear_cache() -> None:
    """Forget the cached MZV values."""
    _core.polylog_clear_cache()


# --------------------------------------------------------------------- words


def mzv_letters(s) -> list[int]:
    """The G-word of an MZV / Euler sum: zeta(s) = (-1)^k G(a; 1), letters 0, 1, -1."""
    a, b = [], 1
    for x in _int_word(s, "mzv"):
        if x < 0:
            b = -b
        a.extend([0] * (abs(x) - 1))
        a.append(b)
    return a


def mzv_dual(s) -> tuple:
    """The dual word: zeta(s) = zeta(dual(s)) for positive indices (reverse
    the 0/1 word and exchange 0 and 1)."""
    s = _int_word(s, "mzv_dual")
    if any(x < 1 for x in s) or not s or s[0] < 2:
        raise ValueError("mzv_dual: a convergent word with positive indices")
    a = [1 - c for c in reversed(mzv_letters(s))]
    out, zeros = [], 0
    for c in a:
        if c == 0:
            zeros += 1
        else:
            out.append(zeros + 1)
            zeros = 0
    return tuple(out)


def stuffle(a, b) -> dict:
    """Quasi-shuffle (stuffle) product of two signed words: zeta(a) zeta(b) =
    sum of zeta(w) * n. Merged letters add their weights and multiply their signs."""
    from functools import lru_cache

    a, b = tuple(_int_word(a, "stuffle")), tuple(_int_word(b, "stuffle"))

    def merge(x, y):
        sign = (1 if x > 0 else -1) * (1 if y > 0 else -1)
        return sign * (abs(x) + abs(y))

    @lru_cache(maxsize=None)
    def rec(u, v):
        if not u:
            return {v: 1}
        if not v:
            return {u: 1}
        out: dict = {}
        for head, part in ((u[0], rec(u[1:], v)), (v[0], rec(u, v[1:])), (merge(u[0], v[0]), rec(u[1:], v[1:]))):
            for w, n in part.items():
                key = (head,) + w
                out[key] = out.get(key, 0) + n
        return out

    return rec(a, b)


def shuffle(a, b) -> dict:
    """Shuffle product of two letter words (G(a) G(b) = sum of G(w) * n)."""
    from functools import lru_cache

    @lru_cache(maxsize=None)
    def rec(u, v):
        if not u:
            return {v: 1}
        if not v:
            return {u: 1}
        out: dict = {}
        for head, part in ((u[0], rec(u[1:], v)), (v[0], rec(u, v[1:]))):
            for w, n in part.items():
                key = (head,) + w
                out[key] = out.get(key, 0) + n
        return out

    return rec(tuple(a), tuple(b))
