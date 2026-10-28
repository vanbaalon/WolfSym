"""Zero recognition: ``is_zero`` and ``equivalent`` returning True, False or None (core plan C3.3).

The ladder, cheapest first; the first rung that decides wins:

1. L0 structure, the rational canonical form and the exponential form of trigonometric functions (``api.equivalent``);
2. exact algebraic numbers (``algebraic.to_algnum``: radicals, nested radicals, ``root`` objects) for closed constants;
3. Calcium (``ca_t``, ``_core.calcium_zero_test``) for closed constants built from rationals, i, pi, exp, log,
   trigonometric functions, radicals and algebraic numbers: ``True`` and ``False`` are both proofs;
4. an Arb enclosure at increasing precision: it may only prove ``False`` (the ball excludes zero). Numerics never
   give ``True``: a ball containing zero returns ``None``.

``None`` means unknown. ``zero_test`` also reports the rung that decided.

>>> from wolfsymb import parse
>>> is_zero(parse('log(2) + log(3) - log(6)'))
True
>>> is_zero(parse('pi - 355/113'))
False
>>> equivalent(parse('sqrt(2) + sqrt(3)'), parse('sqrt(5 + 2 sqrt(6))'))
True
"""

from __future__ import annotations

from fractions import Fraction

from . import _core, api
from ._native import ON as _NATIVE, Fallback as _Fallback
from .errors import BudgetExceeded, UnsupportedDomainError, WolfSymbError

__all__ = ["is_zero", "equivalent", "zero_test", "SCRIPT_FUNCTIONS"]

_CA_FUNCS = {"exp", "log", "sin", "cos", "tan", "atan", "asin", "acos", "Gamma", "erf", "abs", "re", "im", "conj",
             "sqrt"}


def _ca_tree(e, memo):
    """The nested-tuple form of a closed expression for ``calcium_zero_test`` (None when not translatable)."""
    if e in memo:
        return memo[e]
    k = e.kind
    out = None
    if k == "number":
        from .trig import _gauss
        try:
            re_p, im_p = _gauss(e)
        except (ValueError, ZeroDivisionError):
            return None
        out = ("q", str(re_p))
        if im_p:
            out = ("add", out, ("mul", ("q", str(im_p)), ("i",)))
    elif k == "constant":
        out = ("pi",) if str(e) == "pi" else None
    elif k in ("add", "mul"):
        kids = [_ca_tree(a, memo) for a in e.args]
        out = None if any(t is None for t in kids) else (k,) + tuple(kids)
    elif k == "pow":
        b, x = _ca_tree(e.args[0], memo), _ca_tree(e.args[1], memo)
        out = None if b is None or x is None else ("pow", b, x)
    elif k == "call" and e.head.name in _CA_FUNCS and len(e.args) == 1:
        a = _ca_tree(e.args[0], memo)
        out = None if a is None else ("gamma" if e.head.name == "Gamma" else e.head.name, a)  # Calcium's op name
    elif k == "call" and e.head.name in ("sinh", "cosh", "tanh") and len(e.args) == 1:
        a = _ca_tree(e.args[0], memo)
        if a is not None:
            p, m = ("exp", a), ("exp", ("mul", ("q", "-1"), a))
            half = ("q", "1/2")
            s = ("mul", half, ("add", p, ("mul", ("q", "-1"), m)))
            c = ("mul", half, ("add", p, m))
            out = s if e.head.name == "sinh" else c if e.head.name == "cosh" else ("mul", s, ("pow", c, ("q", "-1")))
    elif k == "call" and e.head.name in ("sec", "csc", "cot") and len(e.args) == 1:
        a = _ca_tree(e.args[0], memo)
        if a is not None:
            out = {"sec": ("pow", ("cos", a), ("q", "-1")), "csc": ("pow", ("sin", a), ("q", "-1")),
                   "cot": ("mul", ("cos", a), ("pow", ("sin", a), ("q", "-1")))}[e.head.name]
    memo[e] = out
    return out


def _algebraic_zero(d):
    from .algebraic import to_algnum
    try:
        a = to_algnum(d, 128)
    except (UnsupportedDomainError, WolfSymbError, ValueError):
        return None
    try:
        return bool(a.is_zero())
    except AttributeError:
        from .algebraic import root_reduce
        try:
            return root_reduce(d) == 0
        except (UnsupportedDomainError, WolfSymbError):
            return None


def _numeric_nonzero(d, digits=(30, 100, 300)):
    """True when an Arb ball at some precision excludes zero; None otherwise (never a proof of zero)."""
    for dg in digits:
        try:
            ball = _core.evaluate_arb(d, dg)
        except (WolfSymbError, ValueError, TypeError):
            return None
        re_d, im_d, rad = ball[2], ball[3], ball[4]  # (re, im, re_d, im_d, radius, ...)
        if max(abs(re_d), abs(im_d)) > 2 * rad and (re_d != 0 or im_d != 0):
            return True
    return None


def zero_test(e, seconds: float | None = 20.0):
    """(value, rung): value is True / False / None for ``e == 0``, rung names the deciding step. ``seconds`` is a
    cooperative time budget (None for none); a run out budget gives (None, "timeout")."""
    d = api._as_expr(e)
    if d == 0:
        return True, "L0"
    if _NATIVE[0]:          # the same ladder in C++ (cpp/zerotest, wave 10)
        try:
            return _core.zt_zero_test(d, seconds)
        except _Fallback:
            pass
    if seconds is None:
        return _zero_test(d)
    try:
        with api.time_limit(seconds):
            return _zero_test(d)
    except BudgetExceeded:
        return None, "timeout"


def _zero_test(d):
    from .api import Unknown
    closed = not api.free_symbols(d)
    try:
        r = api.equivalent(d, 0, evidence=True)
    except WolfSymbError:
        r = {"value": Unknown, "method": "error"}
    if r["value"] is True or r["value"] is False:
        return r["value"], r["method"]
    if not closed:
        return None, "undecided"
    z = _algebraic_zero(d)
    if z is not None:
        return z, "algebraic"
    tree = _ca_tree(d, {})
    if tree is not None:
        try:
            res = _core.calcium_zero_test(tree)
        except (WolfSymbError, ValueError):
            res = "unknown"
        if res == "zero":
            return True, "calcium"
        if res == "nonzero":
            return False, "calcium"
    if _numeric_nonzero(d):
        return False, "arb enclosure"
    return None, "undecided"


def is_zero(e, seconds: float | None = 20.0):
    """True, False or None (unknown) for ``e == 0`` by the ladder of the module docstring."""
    return zero_test(e, seconds)[0]


# -- cheap necessary tests for callers that only use a proof of zero (W6-11) ---------------------------------------------
# An identity proved by the ladder (or by trig.trig_identity) holds at every point of the symbols' assumption domain
# (the flags of cpp/expr/expr.hpp: real, positive, negative, nonnegative, nonzero, integer) where the expression is
# defined. So an Arb ball at one such point that excludes zero proves that no rung can return True: the caller may skip
# the ladder. The point is generic (distinct rationals per symbol, inside the flags); a pole, an unevaluable head or a
# ball containing zero gives no conclusion and the caller runs the ladder as before. Only ever used to *skip* a proof
# attempt, never to claim one.
_FLAG_BITS = 63
_GENERIC = ((37, 53), (41, 67), (29, 71), (43, 59), (31, 73), (47, 61), (53, 79), (59, 83), (61, 89), (67, 97))
_GENERIC_INT = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


class _PointCache(dict):
    """The per-call memo of the point tests; clearing it (simplifyext, once per top-level call) also clears the C++
    memo of the same tests, so that a fresh expression is always timed cold."""
    __slots__ = ()

    def clear(self):
        dict.clear(self)
        if _NATIVE[0]:
            _core.zt_clear_caches()


_NZ_CACHE: dict = _PointCache()
_PT_CACHE: dict = {}


def _generic_value(s, i, shift):
    bits = s.assumptions
    if bits & ~_FLAG_BITS:
        return None
    j = (i + shift) % len(_GENERIC)
    if bits & 32:
        v = _GENERIC_INT[j] + (i // len(_GENERIC))
        return api.number(-v if bits & 4 else v)
    p, q = _GENERIC[j]
    p += q * (i // len(_GENERIC))
    return api.rational(-p if bits & 4 else p, q)


def _generic_point(syms, shift=0):
    key = (syms, shift)
    got = _PT_CACHE.get(key)
    if got is None:
        got = {}
        for i, s in enumerate(syms):
            v = _generic_value(s, i, shift)
            if v is None:
                got = None
                break
            got[s] = v
        if len(_PT_CACHE) > 512:
            _PT_CACHE.clear()
        _PT_CACHE[key] = got
    return got


def _ball_at(d, shift=0):
    """(re, im, radius) of d at the generic point ``shift``, or None (no point, a pole, an unevaluable head)."""
    syms = tuple(sorted(api.free_symbols(d), key=lambda s: s.name))
    pt = _generic_point(syms, shift) if syms else {}
    if pt is None:
        return None
    try:
        v = _core.evaluate_arb(api.substitute(d, pt) if pt else d, 15)
    except Exception:  # noqa: BLE001  (any failure is "no conclusion")
        return None
    if not v[5]:
        return None
    re_d, im_d, rad = v[2], v[3], v[4]
    if not (rad == rad and re_d == re_d and im_d == im_d) or rad == float("inf"):
        return None
    return re_d, im_d, rad


def point_nonzero(d) -> bool:
    """True when ``d`` is proved nonzero at a generic point of its symbols' domain (so no exact rung can prove
    ``d == 0``); False means no conclusion."""
    got = _NZ_CACHE.get(d)
    if got is None and _NATIVE[0]:
        try:
            got = _NZ_CACHE[d] = _core.zt_point_nonzero(d)
        except _Fallback:
            pass
    if got is None:
        b = _ball_at(d)
        got = b is not None and max(abs(b[0]), abs(b[1])) > 2 * b[2] and (b[0] != 0 or b[1] != 0)
        if len(_NZ_CACHE) > 4096:
            _NZ_CACHE.clear()
        _NZ_CACHE[d] = got
    return got


def point_nonconstant(d) -> bool:
    """True when ``d`` takes provably different values at two generic points (so it is not a constant function);
    False means no conclusion."""
    key = ("nonconstant", d)
    got = _NZ_CACHE.get(key)
    if got is None and _NATIVE[0]:
        try:
            got = _NZ_CACHE[key] = _core.zt_point_nonconstant(d)
        except _Fallback:
            pass
    if got is None:
        got = False
        if api.free_symbols(d):
            a, b = _ball_at(d), _ball_at(d, 1)
            if a is not None and b is not None:
                dr, di = abs(a[0] - b[0]), abs(a[1] - b[1])
                got = max(dr, di) > 2 * (a[2] + b[2]) + 1e-12 * (abs(a[0]) + abs(a[1]) + abs(b[0]) + abs(b[1]))
        _NZ_CACHE[key] = got
    return got


def proved_zero(d, seconds: float | None = 20.0) -> bool:
    """``is_zero(d, seconds) is True``, with the ladder skipped when ``point_nonzero`` already excludes a proof."""
    d = api._as_expr(d)
    if d == 0:
        return True
    if _NATIVE[0]:
        try:
            return _core.zt_proved_zero(d, seconds)
        except _Fallback:
            pass
    if point_nonzero(d):
        return False
    return zero_test(d, seconds)[0] is True


def equivalent(a, b, seconds: float | None = 20.0):
    """True, False or None (unknown) for ``a == b``; True only by an exact decision."""
    a = api._as_expr(a)
    return is_zero(a - api._as_expr(b, a.context), seconds)


def _tri(v):
    return api.Unknown if v is None else v


SCRIPT_FUNCTIONS = {
    "isZero": lambda e: _tri(is_zero(e)),
    "equivalent": lambda a, b: _tri(equivalent(a, b)),
}
