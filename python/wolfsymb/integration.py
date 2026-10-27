"""Certified numerical definite integration (integration plan P0).

``integrate_numeric(f, x, a, b, digits)`` returns a Ball enclosing the integral of f over [a, b] (real or
complex endpoints joined by a segment; a or b may be infinite on the real line). It rests on Arb's adaptive
Gauss-Legendre integrator with certified holomorphy checks (cpp/numeric/eval.cpp integrate_arb) and
prepares the integrand so that the integrator sees analytic functions on finite segments:

- infinite endpoints: x = a + (1 - s^2)/s^2 (algebraic decay, s in (0, 1]) or x = a - log(s) (an integrand
  with exponential decay), and the mirror images for -oo; (-oo, oo) is split at 0;
- breakpoints: on a real interval, the zeros of the arguments of abs, sign, unitStep, arg, of comparisons
  (piecewise, min, max) and the integer (half-integer) crossings of floor, ceil, truncate, round,
  fractionalPart split the interval exactly (polynomial arguments; roots from solve), and on each piece
  these functions are replaced by the branch they take there;
- endpoint singularities (the integrand has no finite value at the endpoint): x = lo + (hi - lo) s^2 at
  one end, x = lo + (hi - lo) sin(t)^2 at both, which removes square-root singularities (elliptic and
  algebraic integrands) and keeps logarithmic ones integrable.

The Ball is certified when every piece is; otherwise ``certified`` is False and the radius is the
integrator's estimate. ``NumericalPrecisionError`` when the integrator cannot reach the requested digits
(an unremoved singularity, a divergent integral, an oscillatory tail).
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

from . import _core, api
from ._core import Expr
from .errors import NumericalPrecisionError, UnsupportedDomainError

__all__ = ["integrate_numeric"]

_KINKED = {"abs", "sign", "unitStep", "arg"}
_STEPPED = {"floor", "ceil", "truncate", "round", "fractionalPart"}


def _is_inf(v) -> bool:
    return not isinstance(v, Expr) and str(v) in ("oo", "-oo")


def _nodes(e):
    out, seen, stack = [], set(), [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        out.append(n)
        stack.extend(n.args)
    return out


def _value(e) -> float:
    b = api.evaluate(e, backend="arb", digits=20)
    return float(b.real)


_BRANCHED = {"log", "asin", "acos", "atanh", "acosh", "besselY", "besselK", "ellipticK", "ellipticE", "ellipticF",
             "ellipticPi", "carlsonRF", "carlsonRD", "carlsonRJ", "carlsonRC", "carlsonRG",
             "expIntegralEi", "expIntegralE", "hpl", "mpl", "cosIntegral", "coshIntegral", "logIntegral", "polyLog"}


def _regular_at(f, x, point) -> bool:
    """f is analytic at the endpoint as far as we can tell: finite there, and no fractional power, log or
    other branched function has its branch point (a zero argument) there."""
    if not _finite_at(f, x, point):
        return False
    for n in _nodes(f):
        if x not in api.free_symbols(n):
            continue
        arg = None
        if n.kind == "pow" and n.args[1].is_number() and api.floor(n.args[1]) != n.args[1]:
            arg = n.args[0]
        elif n.kind == "call" and n.name in _BRANCHED:
            arg = n.args[-1] if n.name in ("besselY", "besselK", "expIntegralE") else n.args[0]
        if arg is not None:
            try:
                if api.together(api.substitute(arg, {x: point})) == 0:
                    return False
            except Exception:  # noqa: BLE001
                return False
    return True


def _finite_at(f, x, point) -> bool:
    """f has a finite value at the endpoint (exact substitution, then a ball)."""
    try:
        v = api.substitute(f, {x: point})
        b = api.evaluate(v, backend="arb", digits=15)
        return b.radius < 1e10 and abs(complex(b)) < 1e300
    except Exception:  # noqa: BLE001 - undefined at the endpoint: a singularity
        return False


def _real_roots(h, x, lo, hi):
    """Exact real roots of the polynomial numerator of h strictly inside (lo, hi); None when h is not
    rational in x or the roots cannot be made exact."""
    from .solve import solve
    num = api.numerator(api.together(h))
    if x not in api.free_symbols(num):
        return []
    if any(s != x for s in api.free_symbols(num)):
        return None
    try:
        sols = solve([num], [x]).exact()
    except Exception:  # noqa: BLE001
        return None
    out = []
    flo, fhi = _value(lo), _value(hi)
    for s in sols:
        r = s[x]
        if not isinstance(r, Expr):
            return None                       # an AlgebraicNumber (degree >= 3 factor): not an exact expression
        if api.free_symbols(r):
            return None                       # a solution family (sin(x) = 0: x = pi C1) is not a finite list of points
        b = api.evaluate(r, backend="arb", digits=20)
        if b.imag and abs(float(b.imag)) > 1e-30:
            continue
        v = float(b.real)
        if flo < v < fhi:
            out.append(r)
    return out


def _breakpoints(f, x, lo, hi):
    """Exact points of [lo, hi] where a non-holomorphic part of f changes branch; None when they cannot be
    found exactly."""
    pts = []
    for n in _nodes(f):
        if n.kind == "pow" and x in api.free_symbols(n.args[0]) and n.args[1].is_number() \
                and api.floor(n.args[1]) != n.args[1]:
            # a branch point of a fractional power inside the interval: split there (each piece then has an
            # endpoint singularity, which _segment removes by a substitution)
            rs = _real_roots(n.args[0], x, lo, hi)
            if rs:
                pts.extend(rs)
            continue
        if n.kind != "call" or x not in api.free_symbols(n):
            continue
        hs = []
        if n.name in _KINKED:
            hs = [n.args[0]]
        elif n.name in ("lt", "le", "eq", "ne"):
            hs = [n.args[0] - n.args[1]]
        elif n.name in ("min", "max"):
            hs = [a - b for i, a in enumerate(n.args) for b in n.args[i + 1:]]
        elif n.name in _STEPPED:
            # the integers (half-integers for round) that the argument crosses on [lo, hi]
            g = n.args[0]
            if not (lo.is_number() and hi.is_number()):
                return None
            box = api.evaluate_box([g], [x], [[(lo, hi)]])
            if box.status_name(0, 0) != "certified":
                return None
            import math
            glo, ghi = box.bounds(0, 0)
            half = api.rational(1, 2) if n.name == "round" else api.number(0)
            hs = [g - k - half for k in range(math.floor(glo) - 1, math.ceil(ghi) + 2)]
        elif n.name in ("re", "im", "conjugate"):
            continue                              # real-valued arguments on a real interval: smooth
        for h in hs:
            rs = _real_roots(h, x, lo, hi)
            if rs is None:
                return None
            pts.extend(rs)
    uniq = []
    for p in sorted(pts, key=_value):
        if not uniq or abs(_value(p) - _value(uniq[-1])) > 1e-25 or api.together(p - uniq[-1]) != 0:
            uniq.append(p)
    return uniq


def _resolve(f, x, mid):
    """f with its non-holomorphic parts replaced by the branch they take near the real point mid."""
    def at(e):
        return api.substitute(e, {x: mid})

    def resolve(n):
        if n.kind in ("number", "symbol", "constant") or x not in api.free_symbols(n):
            return n
        if n.kind == "pow" and n.args[1].is_number() and api.floor(n.args[1]) != n.args[1] \
                and not _core.has_imaginary(n.args[0]):
            # a real base that is negative on the piece sits on the cut of the principal power: B^e =
            # exp(I pi e) (-B)^e there (exact on the piece; Arb then integrates away from the cut)
            base = resolve(n.args[0])
            try:
                bv = complex(api.evaluate(at(base), backend="arb", digits=15))
            except Exception:  # noqa: BLE001
                bv = None
            if bv is not None and abs(bv.imag) < 1e-30 and bv.real < 0:
                e = n.args[1]
                return api.exp(api.I * api.pi * e) * (-base) ** e
            return api.rebuild(n, [base, n.args[1]])
        if n.kind != "call":
            return api.rebuild(n, [resolve(a) for a in n.args])
        name = n.name
        args = [resolve(a) for a in n.args] if name != "piecewise" else list(n.args)
        if name == "abs":
            return args[0] if _value(at(args[0])) >= 0 else -args[0]
        if name in ("sign", "unitStep", "floor", "ceil", "truncate", "round"):
            return api.number(int(round(_value(at(n)))))
        if name == "fractionalPart":
            return args[0] - api.truncate(at(args[0]))
        if name == "arg":
            return api.number(0) if _value(at(args[0])) > 0 else api.pi
        if name in ("min", "max"):
            vals = [_value(at(a)) for a in args]
            k = vals.index(min(vals) if name == "min" else max(vals))
            return args[k]
        if name == "piecewise":                   # the conditions of the original, not resolved ones
            raw = n.args
            for i in range(0, len(raw) - 1, 2):
                if api.truth(at(raw[i + 1])) is True:
                    return resolve(raw[i])
            return resolve(raw[-1])
        if name in ("lt", "le", "eq", "ne"):
            return api.number(1 if api.truth(at(n)) is True else 0)
        if name in ("re", "conjugate"):
            return args[0]                       # real-valued on the real interval
        if name == "im":
            return api.number(0)
        return api.rebuild(n, args)
    return resolve(f)


def _has_exp_decay(f, x):
    return any(n.kind == "call" and n.name == "exp" and x in api.free_symbols(n) for n in _nodes(f))


def _valuation(e, s):
    """The order of e at s = 0 for e rational in s (a pole counts negative); None otherwise."""
    q = api.together(e)
    num, den = api.numerator(q), api.denominator(q)
    def order(p):
        p = api.expand(p)
        if s not in api.free_symbols(p):
            return 0
        try:
            cs = api.coefficients(p, s)
        except Exception:  # noqa: BLE001 - not a polynomial in s
            return None
        ks = [int(k) for k, v in cs.items() if v != 0]
        return min(ks) if ks else None
    vn, vd = order(num), order(den)
    return None if vn is None or vd is None else vn - vd


def _regularize(g, s):
    """g(s) after a substitution: every power B^(p/q) with B of order v at s = 0 becomes
    s^(v p/q) (B/s^v)^(p/q) (valid for s > 0, where it is integrated), then the whole is brought
    together, so that cancelling powers of s (a square-root singularity against the Jacobian, a decay at
    infinity) cancel exactly and the integrand is analytic at s = 0."""
    def visit(n):
        if n.kind in ("number", "symbol", "constant") or s not in api.free_symbols(n):
            return n
        kids = [visit(a) for a in n.args]
        n = api.rebuild(n, kids)
        if n.kind == "pow":
            base, ex = n.args
            if ex.is_number() and api.floor(ex) != ex:
                v = _valuation(base, s)
                if v:
                    rest = api.together(base / s ** v)
                    return s ** (v * ex) * rest ** ex
        return n
    try:
        return api.together(visit(g))
    except Exception:  # noqa: BLE001 - leave as it is
        return g


def _arb(g, t, lo, hi, digits):
    """Arb's certified integrator, then the double-exponential estimate when it cannot certify."""
    r = _core.integrate_arb(g, t, lo, hi, digits)
    if r[5]:
        return r
    return _core.integrate_de(g, t, lo, hi, digits)


def _segment(f, x, lo, hi, digits):
    """One finite piece: endpoint singularities substituted away and regularized, then integrated."""
    s = api.symbol("wsQuadS")
    sing_lo, sing_hi = not _regular_at(f, x, lo), not _regular_at(f, x, hi)
    if not (sing_lo or sing_hi):
        return _arb(f, x, lo, hi, digits)
    if sing_lo and sing_hi:                       # split at the midpoint: one singular end each
        mid = (lo + hi) / 2
        r1, r2 = _segment(f, x, lo, mid, digits), _segment(f, x, mid, hi, digits)
        return _combine(r1, r2)
    n = _endpoint_power(f, x, lo if sing_lo else hi)
    if sing_lo:
        g = api.substitute(f, {x: lo + (hi - lo) * s ** n}) * n * (hi - lo) * s ** (n - 1)
    else:
        g = api.substitute(f, {x: hi - (hi - lo) * s ** n}) * n * (hi - lo) * s ** (n - 1)
    g = _regularize(g, s)
    if not _regular_at(g, s, api.number(0)):
        # a logarithmic or removable singularity remains: the double-exponential estimate directly
        return _core.integrate_de(f, x, lo, hi, digits)
    return _arb(g, s, api.number(0), api.number(1), digits)


def _endpoint_power(f, x, point):
    """n for the substitution x = point + c s^n: the lcm of the denominators of the fractional powers whose
    base vanishes at the point ((x - a)^(-3/4) needs s^4), at least 2."""
    n = 2
    for e in _nodes(f):
        if e.kind == "pow" and e.args[1].is_number() and api.floor(e.args[1]) != e.args[1]:
            try:
                zero = api.together(api.substitute(e.args[0], {x: point})) == 0
            except Exception:  # noqa: BLE001 - a singular base: not this kind
                zero = False
            if zero:
                q = int(api.denominator(e.args[1]).to_python())
                n = n * q // gcd(n, q)
    return min(n, 12)


def _combine(r1, r2):
    """The sum of two raw integrator results (decimal midpoints, radii, flags)."""
    re = Fraction(r1[0] or "0") + Fraction(r2[0] or "0")
    im = Fraction(r1[1] or "0") + Fraction(r2[1] or "0")
    return (_dec(re), _dec(im), float(re), float(im), r1[4] + r2[4], r1[5] and r2[5], r1[6] and r2[6])


def _dec(q: Fraction) -> str:
    v = api.evaluate(api.rational(q.numerator, q.denominator), backend="arb", digits=60)
    return v.real


def _to_infinity(f, x, a, digits):
    """int_a^oo f dx through a substitution onto (0, 1]: x = a - log(s) for exponential decay (regular
    at s = 0), x = a + (1 - s^2)/s^2 otherwise (algebraic decay faster than 1/x)."""
    s = api.symbol("wsQuadS")
    if _has_exp_decay(f, x):
        return _core.integrate_de_infinite(f, x, a, digits)      # exp-sinh: never evaluated at infinity
    if not _regular_at(f, x, a):
        # a branch point at a (x^(1/3) at 0): [a, a + 1] with the endpoint substitution, then the tail; one map
        # for both ends leaves Arb's integrator a singular endpoint (seconds instead of milliseconds)
        a1 = a + 1
        return _combine(_segment(f, x, a, a1, digits), _to_infinity(f, x, a1, digits))
    # [a, a + 1] directly and the tail by x = a + 1/u: for rational decay the integrand stays analytic with its
    # poles where they were (the map x = a + (1 - s^2)/s^2 crowds them near the interval: seconds for Arb)
    gi = _regularize(api.substitute(f, {x: a + 1 / s}) / s ** 2, s)
    if _finite_at(gi, s, api.number(0)) and _regular_at(gi, s, api.number(0)):
        head = _segment(f, x, a, a + 1, digits)
        tail = _arb(gi, s, api.number(0), api.number(1), digits)
        if tail[5] or tail[6]:
            return _combine(head, tail)
    g = _regularize(api.substitute(f, {x: a + (1 - s ** 2) / s ** 2}) * 2 / s ** 3, s)
    if _finite_at(g, s, api.number(0)):
        if not _regular_at(g, s, api.number(0)):
            # a fractional power left at s = 0 (x^(1/3) decay): the endpoint substitution of _segment
            u = api.symbol("wsQuadU")
            return _segment(api.substitute(g, {s: u}), u, api.number(0), api.number(1), digits)
        return _arb(g, s, api.number(0), api.number(1), digits)
    return _core.integrate_de_infinite(f, x, a, digits)


def _mirror(f, x):
    return api.substitute(f, {x: -x})


class _Acc:
    """Sum of piece results as exact decimals (midpoints) plus radii."""

    def __init__(self):
        self.re, self.im, self.rad, self.ok = Fraction(0), Fraction(0), 0.0, True

    def add(self, r, sign=1):
        re_s, im_s, _, _, rad, accurate, converged = r[:7]
        if not re_s or "nan" in re_s or "inf" in re_s or not (accurate or converged):
            raise NumericalPrecisionError("integrate: the numerical integration did not converge (a singularity, "
                                          "divergence or an oscillatory tail?)")
        self.re += sign * Fraction(re_s)
        self.im += sign * Fraction(im_s) if im_s and im_s != "0" else 0
        self.rad += rad
        self.ok = self.ok and accurate


def integrate_numeric(f, x, a, b, digits: int = 30):
    """A certified Ball for int_a^b f dx (see the module docstring)."""
    f, x = api._as_expr(f), api._as_expr(x)
    if _is_inf(a) or _is_inf(b):
        acc = _Acc()
        if _is_inf(a) and _is_inf(b):
            if str(a) == str(b):
                return api.evaluate(0, backend="arb", digits=digits)
            sgn = 1 if str(b) == "oo" else -1        # (-oo, oo) = (0, oo) + mirror image of (-oo, 0)
            acc.add(_to_infinity(f, x, api.number(0), digits), sgn)
            acc.add(_to_infinity(_mirror(f, x), x, api.number(0), digits), sgn)
        elif _is_inf(b):                              # int_a^(+-oo)
            a = api._as_expr(a)
            if str(b) == "oo":
                acc.add(_to_infinity(f, x, a, digits))
            else:
                acc.add(_to_infinity(_mirror(f, x), x, -a, digits), -1)
        else:                                         # int_(+-oo)^b
            b = api._as_expr(b)
            if str(a) == "-oo":
                acc.add(_to_infinity(_mirror(f, x), x, -b, digits))
            else:
                acc.add(_to_infinity(f, x, b, digits), -1)
        return _ball(acc, digits)
    a, b = api._as_expr(a), api._as_expr(b)
    pts = [a, b]
    real_interval = all(api.free_symbols(v) == set() and api.im(v) == 0 for v in (a, b)) and _value(a) < _value(b)
    if real_interval:
        inner = _breakpoints(f, x, a, b)
        if inner is not None:
            pts = [a] + inner + [b]
    acc = _Acc()
    for lo, hi in zip(pts, pts[1:]):
        g = _resolve(f, x, (lo + hi) / 2) if real_interval else f
        acc.add(_segment(g, x, lo, hi, digits))
    return _ball(acc, digits)


def _ball(acc, digits):
    """The accumulated sum as a Ball with `digits` digits; certified when every piece was accurate."""
    v = api.rational(acc.re.numerator, acc.re.denominator) + \
        api.I * api.rational(acc.im.numerator, acc.im.denominator)
    b = api.evaluate(v, backend="arb", digits=digits)
    return api.Ball(b.real, b.imag, acc.rad, b._re, b._im, acc.ok)
