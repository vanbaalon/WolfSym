"""Directional limits and limsup/liminf (core plan, track C6).

``directional_limit`` gives ``api.limit`` Mathematica's ``Direction`` vocabulary:

* ``"FromAbove"`` and ``-1``: x approaches the point through larger values (Mathematica's convention,
  Direction -> -1 is from above); ``"FromBelow"`` and ``1``: through smaller values;
* ``"Reals"``, ``"TwoSided"``, ``"Both"`` or ``None``: both real sides (they must agree);
* a complex number ``d`` (``I``, ``-1``, ``1 + I``): x = point - d * s with s -> 0+ (any scale of d; so ``-1`` is from above,
  ``-I`` approaches along the positive imaginary side), the one-sided limit along that ray; the engine takes
  the principal branch there, so ``log(x)`` at x -> -1 gives ``+i pi`` for ``d = -I`` and ``-i pi`` for ``d = I``;
* ``"Complexes"``: the limit along eight rays; it is returned when they agree, ``zoo`` when every ray tends
  to infinity, ``Indeterminate`` otherwise (sampled rays, not a proof for a function that is not meromorphic).

``max_limit`` / ``min_limit`` (lim sup / lim inf) return the limit when it exists, and otherwise the extreme
cluster value of a bounded oscillation built from sin, cos, monotone functions, sums and products; anything
else raises ``UnsupportedDomainError``.
"""
from __future__ import annotations

import mpmath

from . import api as _api
from .errors import UnsupportedDomainError

_ABOVE = {"+", "above", "fromabove", "from_above", "fromabove"}
_BELOW = {"-", "below", "frombelow", "from_below"}
_BOTH = {"both", "twosided", "two_sided", "reals", "real", "realsboth"}

_RAYS = [1, -1, 1j, -1j, 1 + 1j, 1 - 1j, -1 + 1j, -1 - 1j]


def _norm_direction(direction):
    """('real', -1|0|1) in the engine's convention (1 = from above), ('complex', d) or ('complexes',)."""
    if direction is None:
        return ("real", 0)
    if isinstance(direction, str):
        k = direction.strip().lower()
        if k in _ABOVE:
            return ("real", 1)
        if k in _BELOW:
            return ("real", -1)
        if k in _BOTH:
            return ("real", 0)
        if k == "complexes":
            return ("complexes",)
        raise ValueError(f"unknown limit direction {direction!r}")
    if isinstance(direction, bool):
        raise ValueError("direction must not be a boolean")
    if isinstance(direction, (int, float)) and not isinstance(direction, complex):
        if direction == -1:
            return ("real", 1)    # Mathematica: Direction -> -1 is from above
        if direction == 1:
            return ("real", -1)   # Direction -> 1 is from below
        if direction == 0:
            return ("real", 0)
        return ("complex", direction)
    return ("complex", direction)


def _ray_limit(expr, x, point, d):
    """Limit along x = point - d s, s -> 0+."""
    ctx = x.context
    dv = _api._point_value(d, ctx)
    s = _api.symbol("wsDirS", ctx)
    while s in _api._core.free_symbols(expr):
        s = _api.symbol(s.name + "X", ctx)
    u = -dv   # the scale of the ray is irrelevant (s -> 0+), so no normalisation
    shifted = _api.substitute(expr, {x: _api._as_expr(point, ctx) + u * s})
    return _api._limit_value(_api._core.limit(shifted, s, 0, 0, 1))


def _is_infinite(v):
    return v is _api.oo or v is _api._minus_oo or v is _api.zoo or isinstance(v, _api.DirectedInfinity)


def _same(a, b):
    if _is_infinite(a) or _is_infinite(b):
        if a is b:
            return True
        return isinstance(a, _api.DirectedInfinity) and isinstance(b, _api.DirectedInfinity) and a == b
    if a is _api.Indeterminate or b is _api.Indeterminate or a is _api.Unknown or b is _api.Unknown:
        return False
    return _api.equivalent(a, b) is True


def directional_limit(expr, x, point, direction=None):
    """Limit of ``expr`` as ``x -> point`` with a Mathematica style ``direction`` (see the module docstring)."""
    kind = _norm_direction(direction)
    if kind[0] == "real":
        names = {0: "both", 1: "+", -1: "-"}
        if point is _api.oo or point is _api._minus_oo:
            if kind[1] != 0:
                raise ValueError("a real direction applies to a finite point; x -> oo has one side")
            return _api.limit(expr, x, point)
        return _api.limit(expr, x, point, names[kind[1]])
    if point is _api.oo or point is _api._minus_oo:
        raise UnsupportedDomainError("complex directions are supported at finite points only")
    if kind[0] == "complex":
        return _ray_limit(_api._as_expr(expr, x.context), x, point, kind[1])
    values = [_ray_limit(_api._as_expr(expr, x.context), x, point, d) for d in _RAYS]
    known = [v for v in values if v is not _api.Unknown]
    if any(v is _api.Indeterminate for v in known) or any(
            not _same(a, b) for a, b in zip(known, known[1:])):
        if known and all(_is_infinite(v) for v in known) and len(known) == len(values):
            return _api.zoo
        return _api.Indeterminate
    if len(known) < len(values):
        return _api.Unknown
    return values[0]


# ---------------------------------------------------------------------------------- limsup / liminf

_INF = mpmath.inf


class _C:
    """The cluster set of a function at the point: its closure has smallest element ``lo`` and largest ``hi``
    (exact expressions or oo/-oo, with their numerical values)."""

    def __init__(self, lo, hi, lo_v=None, hi_v=None):
        self.lo, self.hi = lo, hi
        self.lo_v = _value(lo) if lo_v is None else lo_v
        self.hi_v = _value(hi) if hi_v is None else hi_v

    @property
    def bounded(self):
        return abs(self.lo_v) != _INF and abs(self.hi_v) != _INF

    @property
    def point(self):
        return self.lo_v == self.hi_v


def _value(e):
    if e is _api.oo:
        return mpmath.inf
    if e is _api._minus_oo:
        return -mpmath.inf
    e = _api._as_expr(e)
    b = _api.evaluate(e, backend="arb", digits=40)
    if abs(float(b._im)) > 1e-30 and abs(float(b._im)) > 10 * float(b.radius):
        raise UnsupportedDomainError("limsup/liminf of a complex valued function")
    with mpmath.workdps(45):
        return mpmath.mpf(b.real)


def _exprs(c, lo=True):
    return c.lo if lo else c.hi


def _fail(why):
    raise UnsupportedDomainError(f"max_limit/min_limit: {why}")


def _depends(e, x):
    return x in _api._core.free_symbols(e)


def _simple(e, x, point, side):
    """A convergent value of e (finite expression, oo or -oo), or None when the limit is not found."""
    v = _api.limit(e, x, point, side) if side else _api.limit(e, x, point)
    if v is _api.Indeterminate or v is _api.Unknown or v is _api.zoo or isinstance(v, _api.DirectedInfinity):
        return None
    return v


def _cluster(e, x, point, side):
    if not _depends(e, x):
        return _C(e, e)
    v = _simple(e, x, point, side)
    if v is not None:
        return _C(v, v)
    kind = e.kind
    args = list(e.args)
    if kind == "add":
        cs = [_cluster(a, x, point, side) for a in args]
        osc = [c for c in cs if not c.point]
        if len(osc) > 1:
            _fail("a sum of several oscillating terms (their phases are not related here)")
        rest = [c for c in cs if c.point]
        inf = [c for c in rest if abs(c.lo_v) == _INF]
        if inf:
            if len({c.lo_v for c in inf}) > 1:
                _fail("infinity minus infinity")
            return _C(inf[0].lo, inf[0].lo)
        shift = _api._as_expr(sum(c.lo for c in rest[1:]), x.context) + rest[0].lo if len(rest) > 1 else rest[0].lo
        o = osc[0]
        if abs(o.lo_v) == _INF or abs(o.hi_v) == _INF:
            return _C(o.lo, o.hi, o.lo_v, o.hi_v)
        return _C(o.lo + shift, o.hi + shift)
    if kind == "mul":
        cs = [_cluster(a, x, point, side) for a in args]
        osc = [c for c in cs if not c.point]
        if len(osc) != 1:
            _fail("a product of several oscillating factors")
        o = osc[0]
        rest = [c for c in cs if c.point]
        if any(c.lo_v == 0 for c in rest):
            if any(abs(c.lo_v) == _INF for c in rest):
                _fail("0 times infinity times an oscillation")
            if not o.bounded:
                _fail("a vanishing factor times an unbounded oscillation")
            return _C(_api.number(0), _api.number(0))
        n_inf = [c for c in rest if abs(c.lo_v) == _INF]
        finite = [c for c in rest if abs(c.lo_v) != _INF]
        scale = _api.number(1)
        for c in finite:
            scale = scale * c.lo
        sv = _value(scale) if finite else mpmath.mpf(1)
        sign = 1 if sv > 0 else -1
        for c in n_inf:
            sign *= 1 if c.lo_v > 0 else -1
        if not n_inf:
            if not o.bounded:
                _fail("an unbounded oscillation")
            a, b = o.lo * scale, o.hi * scale
            return _C(a, b) if sv > 0 else _C(b, a)
        lo, hi = (o.lo_v, o.hi_v) if sign > 0 else (-o.hi_v, -o.lo_v)
        if lo == 0 or hi == 0:
            _fail("an oscillation touching 0 times a divergent factor")
        lo_e = _api._minus_oo if lo < 0 else _api.oo
        hi_e = _api.oo if hi > 0 else _api._minus_oo
        return _C(lo_e, hi_e)
    if kind == "pow":
        base, ex = args
        if _depends(ex, x) or not ex.is_number:
            _fail("a non-constant exponent")
        c = _cluster(base, x, point, side)
        if not c.bounded:
            _fail("a power of an unbounded oscillation")
        ev = _value(ex)
        if ev != int(ev):
            if c.lo_v < 0:
                _fail("a fractional power of a sign-changing oscillation")
            pts = [(c.lo, c.lo_v), (c.hi, c.hi_v)]
        else:
            n = int(ev)
            if n < 0 and c.lo_v <= 0 <= c.hi_v:
                _fail("a negative power of an oscillation through 0")
            pts = [(c.lo, c.lo_v), (c.hi, c.hi_v)]
            if n % 2 == 0 and c.lo_v < 0 < c.hi_v:
                pts.append((_api.number(0), mpmath.mpf(0)))
        vals = [(p ** ex, v ** ev) for p, v in pts]
        lo = min(vals, key=lambda t: t[1])
        hi = max(vals, key=lambda t: t[1])
        return _C(lo[0], hi[0], lo[1], hi[1])
    if kind == "call" and len(args) == 1:
        name = e.head.name
        a = _cluster(args[0], x, point, side)
        if name in ("sin", "cos"):
            full = _C(_api.number(-1), _api.number(1))
            if abs(a.lo_v) == _INF or abs(a.hi_v) == _INF or a.hi_v - a.lo_v >= 2 * mpmath.pi:
                return full
            fn = (lambda t: _api.sin(t)) if name == "sin" else (lambda t: _api.cos(t))
            cands = [(fn(a.lo), None), (fn(a.hi), None)]
            top = mpmath.pi / 2 if name == "sin" else mpmath.mpf(0)   # maxima at top + 2 pi k, minima at top + pi + 2 pi k
            k0 = int(mpmath.ceil((a.lo_v - top) / (2 * mpmath.pi)))
            if top + 2 * mpmath.pi * k0 <= a.hi_v:
                cands.append((_api.number(1), None))
            k1 = int(mpmath.ceil((a.lo_v - top - mpmath.pi) / (2 * mpmath.pi)))
            if top + mpmath.pi + 2 * mpmath.pi * k1 <= a.hi_v:
                cands.append((_api.number(-1), None))
            vals = [(ex, _value(ex)) for ex, _ in cands]
            lo = min(vals, key=lambda t: t[1])
            hi = max(vals, key=lambda t: t[1])
            return _C(lo[0], hi[0], lo[1], hi[1])
        mono = {"exp": _api.exp, "atan": _api.atan, "tanh": _api.tanh, "sinh": _api.sinh, "asinh": _api.asinh}
        if name in mono and a.bounded:
            return _C(mono[name](a.lo), mono[name](a.hi))
        _fail(f"the function {name} of an oscillating argument")
    _fail("this expression is not a recognised bounded oscillation")


def _combined(expr, x, point):
    expr = _api._as_expr(expr, x.context)
    if point is _api.oo or point is _api._minus_oo:
        return [_cluster(expr, x, point, None)]
    return [_cluster(expr, x, point, "+"), _cluster(expr, x, point, "-")]


def max_limit(expr, x, point):
    """Upper limit (lim sup) of ``expr`` as ``x -> point`` (a number, expression, oo or -oo; two-sided at a finite point).

    The ordinary limit when it exists; otherwise the largest cluster value of a bounded oscillation, e.g.
    ``max_limit(sin(1/x), x, 0)`` is 1 and ``max_limit(x sin(x), x, oo)`` is oo.
    """
    cs = _combined(expr, x, point)
    return max(cs, key=lambda c: c.hi_v).hi


def min_limit(expr, x, point):
    """Lower limit (lim inf) of ``expr`` as ``x -> point``; see ``max_limit``."""
    cs = _combined(expr, x, point)
    return min(cs, key=lambda c: c.lo_v).lo
