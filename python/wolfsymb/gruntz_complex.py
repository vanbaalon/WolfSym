"""Limits of complex-valued exp-log functions at +infinity (core plan C6, wave 9, W9-5).

``wolfsymb.gruntz`` decides limits of real functions only: its rewrites (log(exp h) = h, exp(h)^p = exp(p h)) and
its bounds on oscillating factors fail for complex values. This module reduces a complex-valued function f of the
real variable x -> +oo to real ones and calls Gruntz's algorithm on those:

* **cartesian split** f = u + i v with u, v real exp-log expressions, by structural recursion with explicit branch
  tracking of the principal logarithm (Mathematica's and DLMF 4.2's convention, arg in (-pi, pi]): for log a with
  a = p + i q, log a = log|a| + i arg a and

      arg a = atan(q/p)            if p > 0 eventually,
            = pi/2 - atan(p/q)     if q > 0 eventually,
            = -pi/2 - atan(p/q)    if q < 0 eventually,
            = pi                   if q = 0 and p < 0 eventually,

  the eventual signs coming from Gruntz's algorithm itself (the sign of the leading coefficient). When no sign is
  known (a turning around the origin, e.g. a = exp(i x)), arg a is replaced by pi s with a bounded parameter
  s in [-1, 1], exactly as Gruntz treats sin and cos of an unbounded argument: the value is then decided only when it
  does not depend on s. Powers are b^p = exp(p log b); exp(u + i v) = e^u (cos v + i sin v);
  sin(u + i v) = sin u cosh v + i cos u sinh v; atan z = (i/2)(log(1 - i z) - log(1 + i z)) (DLMF 4.23.26);
* **modulus** |f| structurally (|ab| = |a||b|, |b^p| = |b|^Re p exp(-Im p arg b), |exp a| = exp(Re a)), so that a
  rotating phase cancels exactly (|x exp(i x)| = x) instead of leaving sin^2 + cos^2 to the algorithm;
* **combination**: both parts finite give u0 + i v0; an infinite part gives Mathematica's DirectedInfinity with the
  direction lim (u + i v)/|f| when it exists (lim v/u when both parts are infinite); |f| -> oo with a direction that
  is not decided gives ComplexInfinity (|f| -> oo is proved; the direction may turn); |f| -> 0 gives 0;
  a finite limit that depends on one rotating angle t = g(x) -> oo, and takes two different values at two angles
  (certified enclosures), proves that the limit does not exist: Indeterminate.

References: D. Gruntz, "On computing limits in a symbolic manipulation system" (ETH thesis, 1996), §3.5 (oscillating
and complex functions are outside the algorithm; this module is the reduction around it); DLMF §4.2 and §4.23
(principal branches); J. van der Hoeven, "Transseries and real differential algebra" (LNM 1888, 2006) for the real
exp-log fields the parts live in.

Soundness: every rule is an identity for the principal branches on the eventual region selected by a proved sign,
or replaces a quantity by a parameter over its whole range; every undecided step raises ``_Fail`` (caller: Unknown).
"""
from __future__ import annotations

from fractions import Fraction

import mpmath

from . import api as _api
from . import gruntz as _g
from .gruntz import _Fail, _depends, _PLUS, _MINUS

COMPLEX_CREDITS = [
    "Gruntz: On computing limits in a symbolic manipulation system (PhD thesis, ETH Zurich, 1996)",
    "NIST DLMF §4.2, §4.23: principal branches of log, powers and atan",
]

_REAL_CALLS = frozenset(("exp", "log", "sin", "cos", "tan", "atan", "abs", "sinh", "cosh", "tanh", "coth", "asinh",
                         "acosh", "atanh", "asin", "acos"))


_MAX_LEAVES = 320


def _size(e):
    return _api._core.leaf_count(e)


def _zero():
    return _api.number(0)


def _is0(e):
    return e.kind == "number" and e == 0


class _Split:
    """Cartesian parts, moduli and arguments of the subexpressions of one limit problem (x -> +oo)."""

    def __init__(self, ctx):
        self.ctx = ctx
        self.x = ctx.x
        self.memo = {}
        self.signs = {}
        self.args = {}       # bounded argument parameters: symbol -> the node whose arg it stands for

    # ------------------------------------------------------------------------------------------- helpers
    def sign(self, e):
        """Eventual sign (1, -1, 0) of the real expression e, or None."""
        if e in self.signs:
            return self.signs[e]
        s = None
        try:
            if e.kind == "number":
                f = Fraction(e.to_python())
                s = (f > 0) - (f < 0)
            elif not _depends(e, self.x):
                if not any(p in _api._core.free_symbols(e) for p in self.ctx.osc):
                    s = _g._ball_sign(e)
            else:
                s = _g._lim(e, self.ctx)[1]
        except (_Fail, RecursionError, ArithmeticError, ZeroDivisionError, TypeError, ValueError):
            s = None
        except Exception:  # noqa: BLE001  (unsupported domain etc.)
            s = None
        self.signs[e] = s
        return s

    def real(self, e):
        return _g.is_eventually_real(e, self.x, self.ctx)

    def param(self, node):
        """A bounded parameter s in [-1, 1] (Gruntz's oscillation parameter) for arg(node) = pi s."""
        for s, n in self.args.items():
            if n == node:
                return s
        s = self.ctx.fresh("wsArg")
        self.args[s] = node
        self.ctx.osc[s] = node
        return s

    @staticmethod
    def mul(a, b):
        (p, q), (r, s) = a, b
        if _is0(q) and _is0(s):
            return p * r, _zero()
        if _is0(q):
            return p * r, p * s
        if _is0(s):
            return p * r, q * r
        return p * r - q * s, p * s + q * r

    @staticmethod
    def exp_pair(u, v):
        m = _api.exp(u)
        if _is0(v):
            return m, _zero()
        return m * _api.cos(v), m * _api.sin(v)

    # ------------------------------------------------------------------------------------------- split
    def split(self, e):
        """(u, v), real expressions with e = u + i v for all large x."""
        r = self.memo.get(e)
        if r is None:
            r = self._split(e)
            if _size(r[0]) + _size(r[1]) > _MAX_LEAVES:
                # the zero tests of Gruntz's leading coefficients (simplify of trig expansions) blow up on large
                # parts (cos(exp(atan(I log x)^3)) took > 1.5 GB): give up instead
                raise _Fail("parts too large")
            self.memo[e] = r
        return r

    def _split(self, e):
        k = e.kind
        if k == "number":
            if _g._real_number(e):
                return e, _zero()
            return _api.re(e), _api.im(e)
        if k == "constant":
            return e, _zero()
        if k == "symbol":
            if e == self.x or e in self.ctx.osc:
                return e, _zero()
            raise _Fail("a symbol other than the variable")
        if self.real(e):
            return e, _zero()
        if k == "add":
            us, vs = [], []
            for a in e.args:
                u, v = self.split(a)
                us.append(u)
                vs.append(v)
            return _api.add(*us) if len(us) > 1 else us[0], _api.add(*vs) if len(vs) > 1 else vs[0]
        if k == "mul":
            out = (_api.number(1), _zero())
            for a in e.args:
                out = self.mul(out, self.split(a))
            return out
        if k == "pow":
            return self._pow(*e.args)
        if k == "call":
            if not e.head.is_builtin or len(e.args) != 1 or e.name not in _REAL_CALLS:
                raise _Fail("unsupported function")
            return self._call(e.name, e.args[0])
        raise _Fail("unsupported node")

    def _recip(self, u, v):
        if _is0(v):
            return 1 / u, _zero()
        d = u ** 2 + v ** 2
        return u / d, -v / d

    def _pow(self, b, p):
        bu, bv = self.split(b)
        if p.kind == "number" and _g._real_number(p):
            f = Fraction(p.to_python())
            if f.denominator == 1 and abs(f.numerator) <= 8:
                n = abs(f.numerator)
                if _is0(bv):
                    return bu ** p, _zero()
                base = (bu, bv) if f > 0 else self._recip(bu, bv)
                out = (_api.number(1), _zero())
                for _ in range(n):
                    out = self.mul(out, base)
                return out
        pu, pv = self.split(p)
        if _is0(bv):
            s = self.sign(bu)
            if s == 1:
                if _is0(pv):
                    return bu ** pu, _zero()
                m = bu ** pu
                ang = pv * _api.log(bu)
                return m * _api.cos(ang), m * _api.sin(ang)
            if s == -1:
                if _is0(pv):
                    m = (-bu) ** pu
                    ang = _api.pi * pu
                    return m * _api.cos(ang), m * _api.sin(ang)
                return self.exp_pair(*self.mul((pu, pv), (_api.log(-bu), _api.pi)))
            raise _Fail("power of a real base of unknown sign")
        lu, lv = self.log_pair(b)
        if _is0(pv):
            # b^p = |b|^p exp(i p arg b) for real p
            m = self.modulus(b) ** pu
            ang = pu * lv
            return m * _api.cos(ang), m * _api.sin(ang)
        return self.exp_pair(*self.mul((pu, pv), (lu, lv)))

    def arg(self, b):
        """arg b in (-pi, pi], a real expression (possibly pi s with a bounded parameter s)."""
        if b in self.args.values():
            return _api.pi * self.param(b)
        bu, bv = self.split(b)
        if _is0(bv):
            s = self.sign(bu)
            if s == 1:
                return _zero()
            if s == -1:
                return _api.pi
            raise _Fail("argument of a real expression of unknown sign")
        su = self.sign(bu)
        if su == 1:
            return _api.atan(bv / bu)
        sv = self.sign(bv)
        if sv == 1:
            return _api.pi / 2 - (_api.atan(bu / bv) if not _is0(bu) else 0)
        if sv == -1:
            return -_api.pi / 2 - (_api.atan(bu / bv) if not _is0(bu) else 0)
        if su == 0 and sv == 0:
            raise _Fail("argument of zero")
        return _api.pi * self.param(b)

    def log_pair(self, b):
        bu, bv = self.split(b)
        if _is0(bv):
            s = self.sign(bu)
            if s == 1:
                return _api.log(bu), _zero()
            if s == -1:
                return _api.log(-bu), _api.pi
            raise _Fail("log of a real expression of unknown sign")
        return _api.log(self.modulus(b)), self.arg(b)

    def modulus(self, e):
        """|e|, a real expression, eventually positive (e not eventually 0)."""
        k = e.kind
        if k == "mul":
            out = _api.number(1)
            for a in e.args:
                out = out * self.modulus(a)
            return out
        if k == "pow":
            b, p = e.args
            pu, pv = self.split(p)
            if _is0(pv):
                return self.modulus(b) ** pu
            return self.modulus(b) ** pu * _api.exp(-pv * self.arg(b))
        if k == "call" and e.head.is_builtin and e.name == "exp" and len(e.args) == 1:
            return _api.exp(self.split(e.args[0])[0])
        u, v = self.split(e)
        if _is0(v):
            s = self.sign(u)
            if s == 1:
                return u
            if s == -1:
                return -u
            return (u ** 2) ** _api.rational(1, 2)
        return (u ** 2 + v ** 2) ** _api.rational(1, 2)

    def _call(self, nm, a):
        u, v = self.split(a)
        if nm == "exp":
            return self.exp_pair(u, v)
        if nm == "log":
            return self.log_pair(a)
        if nm == "abs":
            return self.modulus(a), _zero()
        if _is0(v):
            if nm in ("sin", "cos", "tan", "atan", "sinh", "cosh", "tanh", "coth", "asinh"):
                return getattr(_api, nm)(u), _zero()
            raise _Fail("inverse function outside its real domain")
        if nm in ("sin", "cos"):
            ch = (_api.exp(v) + _api.exp(-v)) / 2
            sh = (_api.exp(v) - _api.exp(-v)) / 2
            if nm == "sin":
                return _api.sin(u) * ch, _api.cos(u) * sh
            return _api.cos(u) * ch, -_api.sin(u) * sh
        # DLMF 4.21.39, 4.35.33-34 and their tan/tanh forms: compact, no division of sums
        if nm == "tan":
            d = _api.cos(2 * u) + _api.cosh(2 * v)
            return _api.sin(2 * u) / d, _api.sinh(2 * v) / d
        if nm == "sinh":
            return _api.sinh(u) * _api.cos(v), _api.cosh(u) * _api.sin(v)
        if nm == "cosh":
            return _api.cosh(u) * _api.cos(v), _api.sinh(u) * _api.sin(v)
        if nm == "tanh":
            d = _api.cosh(2 * u) + _api.cos(2 * v)
            return _api.sinh(2 * u) / d, _api.sin(2 * v) / d
        if nm == "coth":
            d = _api.cosh(2 * u) - _api.cos(2 * v)
            return _api.sinh(2 * u) / d, -_api.sin(2 * v) / d
        if nm == "atan":
            i = _api.I
            l1 = self.log_pair(1 - i * a)
            l2 = self.log_pair(1 + i * a)
            d = (l1[0] - l2[0], l1[1] - l2[1])
            return -d[1] / 2, d[0] / 2        # (i/2) (d0 + i d1)
        raise _Fail("complex argument of an inverse function")

    def _div(self, a, b):
        return self.mul(a, self._recip(*b))


# ----------------------------------------------------------------------------------------------- limits


def _try(e, ctx):
    """('fin', value) | ('+',) | ('-',) | ('osc', value) | None: Gruntz on a real expression."""
    try:
        if not _g.is_eventually_real(e, ctx.x, ctx):
            return None
        v, _s = _g._lim(e, ctx)
    except (_Fail, RecursionError, ArithmeticError, ZeroDivisionError, TypeError, ValueError):
        return None
    except Exception:  # noqa: BLE001
        return None
    if v == _PLUS:
        return ("+",)
    if v == _MINUS:
        return ("-",)
    if any(s in _api._core.free_symbols(v) for s in ctx.osc):
        return ("osc", v)
    return ("fin", v)


def _direction(du, dv):
    """DirectedInfinity / oo / -oo for the unit direction du + i dv."""
    if _is0(dv):
        s = _g._ball_sign(du)
        if s == 1:
            return _api.oo
        if s == -1:
            return _api._minus_oo
        raise _Fail("direction")
    if _is0(du):
        return _api.DirectedInfinity(_api.I * _g._ball_sign(dv))
    d = du + _api.I * dv
    try:
        t = _api.simplify(d)
        if _size(t) < _size(d):
            d = t
    except Exception:  # noqa: BLE001
        pass
    return _api.DirectedInfinity(d)


def _unit(c):
    """c/|c| for a nonzero complex constant c = (cu, cv)."""
    cu, cv = c
    if _is0(cv):
        return (_api.number(_g._ball_sign(cu)), _zero())
    if _is0(cu):
        return (_zero(), _api.number(_g._ball_sign(cv)))
    m = (cu ** 2 + cv ** 2) ** _api.rational(1, 2)
    return (cu / m, cv / m)


def complex_limit(expr, x):
    """Limit of a complex-valued exp-log expression as the real x -> +oo: an Expr, oo, -oo, DirectedInfinity, zoo or
    Indeterminate; raises ``_Fail`` when undecided."""
    ctx = _g._Ctx(x)
    sp = _Split(ctx)
    u, v = sp.split(expr)
    for part in (u, v):
        if not _g.is_eventually_real(part, x, ctx):
            raise _Fail("a part is not real")
    if _is0(v):
        r = _try(u, ctx)
        if r is None:
            raise _Fail("real part undecided")
        if r[0] == "+":
            return _api.oo
        if r[0] == "-":
            return _api._minus_oo
        if r[0] == "fin":
            return r[1]
        return _indeterminate(r[1], (u, v), ctx)
    ru, rv = _try(u, ctx), _try(v, ctx)
    if ru and rv and ru[0] == "fin" and rv[0] == "fin":
        return ru[1] + _api.I * rv[1]
    if ru and rv and ru[0] in "+-" and rv[0] in ("fin", "osc"):
        return _api.oo if ru[0] == "+" else _api._minus_oo
    if ru and rv and rv[0] in "+-" and ru[0] in ("fin", "osc"):
        return _api.DirectedInfinity(_api.I if rv[0] == "+" else -_api.I)
    if ru and rv and ru[0] in "+-" and rv[0] in "+-":
        su = 1 if ru[0] == "+" else -1
        r = _try(v / u, ctx)
        if r and r[0] == "fin":
            c = (_api.number(su), su * r[1])
            return _direction(*_unit(c))
        if r and r[0] in "+-":
            return _api.DirectedInfinity(_api.I if rv[0] == "+" else -_api.I)
    # a part oscillates or is undecided: the modulus decides whether f -> 0 or |f| -> oo
    m = sp.modulus(expr)
    rm = _try(m, ctx)
    if rm and rm[0] == "fin" and _g._ball_sign(rm[1]) == 0:
        return _api.number(0)
    if rm and rm[0] == "+":
        du, dv = _try(u / m, ctx), _try(v / m, ctx)
        if du and dv and du[0] == "fin" and dv[0] == "fin":
            return _direction(du[1], dv[1])
        return _api.zoo
    if ru and rv and ru[0] in ("fin", "osc") and rv[0] in ("fin", "osc"):
        return _indeterminate(ru[1] + _api.I * rv[1], (u, v), ctx)
    raise _Fail("complex limit undecided")


# ------------------------------------------------------------------------------------------ Indeterminate


def _indeterminate(value, parts, ctx, signs=False):
    """A finite limit value that depends on oscillation parameters: Indeterminate when the parameters all stand
    for sin/cos of one argument g(x) -> +-oo and the value differs at two angles (certified); else _Fail.

    Why this is sound: Gruntz's expansion is uniform in the bounded parameters, so f(x) = V(g(x)) + o(1) with V
    continuous and 2 pi-periodic; g is continuous and unbounded, so g(x) runs through t1 + 2 pi k and t2 + 2 pi k for
    arbitrarily large x, and f has the two accumulation values V(t1) != V(t2)."""
    syms = [s for s in _api._core.free_symbols(value) if s in ctx.osc]
    if not syms:
        raise _Fail("no parameter")
    g = None
    trig = {}
    for s in syms:
        n = ctx.osc[s]
        if not (n.kind == "call" and n.name in ("sin", "cos") and len(n.args) == 1):
            raise _Fail("parameter is not sin/cos")
        a = n.args[0]
        if g is None:
            g = a
        elif a != g:
            raise _Fail("several oscillating arguments")
        trig[s] = n.name
    try:
        r = _g._lim(g, ctx)[0]
    except _Fail:
        raise _Fail("argument of the oscillation") from None
    if r not in (_PLUS, _MINUS):
        raise _Fail("argument of the oscillation is bounded")
    vals = []
    for t in (_api.rational(1, 3), _api.rational(1, 3) + _api.pi * _api.rational(2, 3),
              _api.rational(1, 3) + _api.pi * _api.rational(4, 3), _api.rational(1, 3) + _api.pi):
        sub = {s: (_api.sin(t) if trig[s] == "sin" else _api.cos(t)) for s in syms}
        vals.append(_api.substitute(value, sub))
    if signs:
        # f ~ V(g(x)) w^e with e < 0: V of both signs at two angles gives values -> +oo and -> -oo
        sg = []
        for v in vals:
            try:
                sg.append(_g._ball_sign(v))
            except _Fail:
                sg.append(0)
        if 1 in sg and -1 in sg:
            return _api.Indeterminate
        raise _Fail("leading coefficient of one sign at the sample angles")
    for i in range(len(vals)):
        for j in range(i + 1, len(vals)):
            d = vals[i] - vals[j]
            try:
                b = _api.evaluate(d, None, backend="arb", digits=30)
                mag = max(abs(mpmath.mpf(b.real)), abs(mpmath.mpf(b.imag)))
                if mag > 10 * mpmath.mpf(b.radius) and mag > 1e-20:
                    return _api.Indeterminate
            except Exception:  # noqa: BLE001
                continue
    raise _Fail("value does not visibly depend on the parameters")
