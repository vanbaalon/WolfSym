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
from .errors import BudgetExceeded, UnsupportedDomainError, WolfSymbError

__all__ = ["is_zero", "equivalent", "zero_test", "SCRIPT_FUNCTIONS"]

_CA_FUNCS = {"exp", "log", "sin", "cos", "tan", "atan", "asin", "acos", "gamma", "erf", "abs", "re", "im", "conj",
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
        out = None if a is None else (e.head.name, a)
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
