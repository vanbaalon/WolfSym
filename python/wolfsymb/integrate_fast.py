"""Fast paths for everyday elementary integrands (wave 6, W6-6).

Two classes that the general rules solve through a full simplification of the result are answered
directly, in a closed form that is already compact:

- sum of  c x^k e^{a x} {1, cos(b x), sin(b x)}  with rational c, a, b and integer k >= 0: the method of
  undetermined coefficients in its complex form, the antiderivative of R(x) e^{z x} being
  e^{z x} sum_j (-1)^j R^(j)(x) / z^(j+1) with z = a + i b (the tabular / repeated-by-parts rule; the
  classical integration-by-parts reduction), with R = P - i Q for the cosine and sine polynomials P, Q;
- sum of  c x^m log(x)^n  (integers m, n >= 0): the reduction formula
  int x^m log^n x dx = x^(m+1) sum_j (-1)^j n!/(n-j)! log^(n-j) x / (m+1)^(j+1)  (m != -1),
  log^(n+1) x / (n+1)  (m = -1)  (Gradshteyn-Ryzhik 2.723).

Wave 6 (W6-9) adds three more classes, each with closed forms in Mathematica's printed shape:

- products of integer powers of sin/cos (or sinh/cosh) of rational multiples of x: reduction to a sum of
  multiple angles through z = e^{i w x} (sin = (z - 1/z)/2i, cos = (z + 1/z)/2), then termwise integration;
- (a x + b) q^(+-1/2) and 1/(x sqrt(q)) for a quadratic q = a x^2 + b x + c with rational coefficients: completion
  of the square (Gradshteyn-Ryzhik 2.261, 2.262, 2.266, 2.267: asinh, acosh as a logarithm, asin, atanh, atan) and the
  reduction int sqrt(q) = (2 a x + b) sqrt(q) / (4 a) + (4 a c - b^2) / (8 a) int dx / sqrt(q);
- polynomial times atan, atanh, asin, acos, asinh or log of a linear argument by parts, int P g(u) du = R g - int R g',
  with the constant of R = int P chosen so that the remaining integral has no inverse-function term other than the
  one forced by the residue (the rational part by division by u^2 +- 1, the algebraic part by the recursion
  I_k = eps (u^(k-1) sqrt(1 + eps u^2) - (k - 1) I_(k-2)) / k, the same reduction that Mathematica prints).

Every result is checked by differentiation by the caller (``verified``); anything outside the classes
returns None. Wave 9 (W9-3): ``exact_check``/``exact_zero`` decide d/dx F - f = 0 exactly in
Q(x)(sqrt g_1, ..., sqrt p_1, ..., i)[T_1^q, ...] (see the comment above ``_AlgField``): A + B sqrt(q) = 0 iff A = B = 0,
by integer polynomial arithmetic; it replaced the certified numeric check for the radical closed forms (no fallback on
the 219 random fast-path cases of the tests).
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd

from ._core import Expr
from .api import acos, asin, asinh, atan, atanh, cos, cosh, exp, expand, log, number, rational, sin, sinh, sqrt

__all__ = ["fast_antiderivative"]


def _rat(e):
    if isinstance(e, Expr) and e.kind == "number":
        try:
            v = e.to_python()
        except TypeError:
            return None
        if isinstance(v, (int, Fraction)):
            return Fraction(v)
    return None


def _lin(e, x):
    """c with e = c x (rational c), else None."""
    if e == x:
        return Fraction(1)
    if e.kind == "mul" and len(e.args) == 2:
        c = _rat(e.args[0])
        if c is not None and e.args[1] == x:
            return c
    return None


def _q(c: Fraction) -> Expr:
    return number(c.numerator) if c.denominator == 1 else rational(c.numerator, c.denominator)


def _terms(f: Expr):
    return expand(f).args if expand(f).kind == "add" else (expand(f),)


def _parse(term, x):
    """(coef, k, a, trig, b, m, n): c x^k e^{a x} trig(b x) log(x)^n, or None."""
    coef, k, a, trig, b, n = Fraction(1), 0, Fraction(0), None, Fraction(0), 0
    for fac in (term.args if term.kind == "mul" else (term,)):
        c = _rat(fac)
        if c is not None:
            coef *= c
        elif fac == x:
            k += 1
        elif fac.kind == "pow" and fac.args[0] == x:
            p = _rat(fac.args[1])
            if p is None or p.denominator != 1:
                return None
            k += int(p)
        elif fac.kind == "pow" and fac.args[0].kind == "call" and fac.args[0].name == "log" and fac.args[0].args[0] == x:
            p = _rat(fac.args[1])
            if p is None or p.denominator != 1 or p < 1:
                return None
            n += int(p)
        elif fac.kind == "call" and fac.name == "log" and fac.args[0] == x:
            n += 1
        elif fac.kind == "call" and fac.name == "exp":
            c = _lin(fac.args[0], x)
            if c is None:
                return None
            a += c
        elif fac.kind == "call" and fac.name in ("sin", "cos") and trig is None:
            c = _lin(fac.args[0], x)
            if c is None or c == 0:
                return None
            trig, b = fac.name, c
            if b < 0:
                b = -b
                if trig == "sin":
                    coef = -coef
        else:
            return None
    return coef, k, a, trig, b, n


def _poly_expr(cs, x) -> Expr:
    """sum cs[i] x^i, integer coefficients."""
    out = None
    for i, c in enumerate(cs):
        if c == 0:
            continue
        t = number(int(c)) if i == 0 else (x if c == 1 and i == 1 else (x ** i if c == 1 else number(int(c)) * (x if i == 1 else x ** i)))
        out = t if out is None else out + t
    return out if out is not None else number(0)


def _clear(*polys):
    """Integer coefficient lists, and the rational scale g/D with the original = (g/D) * integer lists."""
    den = 1
    for p in polys:
        for c in p:
            den = den * c.denominator // gcd(den, c.denominator)
    ints = [[int(c * den) for c in p] for p in polys]
    g = 0
    for p in ints:
        for c in p:
            g = gcd(g, abs(c))
    g = g or 1
    return [[c // g for c in p] for p in ints], Fraction(g, den)


def _cmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def _expo_part(terms, x):
    groups = {}
    for coef, k, a, trig, b, n in terms:
        g = groups.setdefault((a, b), ({}, {}))
        (g[1] if trig == "sin" else g[0])[k] = g[1 if trig == "sin" else 0].get(k, 0) + coef
    out = None
    for (a, b), (P, Q) in groups.items():
        deg = max(list(P) + list(Q))
        R = [(P.get(k, Fraction(0)), -Q.get(k, Fraction(0))) for k in range(deg + 1)]
        z = (a, b)
        zi = (a / (a * a + b * b), -b / (a * a + b * b))          # 1/z
        S = [(Fraction(0), Fraction(0))] * (deg + 1)
        # S = sum_j (-1)^j R^(j) / z^(j+1), computed by Horner in the derivative order
        cur = [list(r) for r in R]
        power = zi
        for j in range(deg + 1):
            sign = -1 if j % 2 else 1
            for k in range(deg + 1 - j):
                t = _cmul(tuple(cur[k]), power)
                S[k] = (S[k][0] + sign * t[0], S[k][1] + sign * t[1])
            cur = [[cur[k + 1][0] * (k + 1), cur[k + 1][1] * (k + 1)] for k in range(len(cur) - 1)]
            power = _cmul(power, zi)
        cs = [s[0] for s in S]
        sn = [-s[1] for s in S]
        ints, scale = _clear(cs, sn)
        pc, ps = ints
        if b == 0:
            body = _poly_expr(pc, x)
        else:
            parts = []
            if any(pc):
                parts.append(cos(_q(b) * x) * _poly_expr(pc, x))
            if any(ps):
                parts.append(sin(_q(b) * x) * _poly_expr(ps, x))
            if not parts:
                continue
            body = parts[0] if len(parts) == 1 else parts[0] + parts[1]
        t = (exp(_q(a) * x) if a != 0 else number(1)) * body
        if scale != 1:
            t = t * _q(scale)
        out = t if out is None else out + t
    return out


def _log_part(terms, x):
    by_m = {}
    for coef, k, a, trig, b, n in terms:
        by_m.setdefault(k, {})
        by_m[k][n] = by_m[k].get(n, Fraction(0)) + coef
    L = log(x)
    out = None
    for m, byn in by_m.items():
        if m == -1:
            for n, c in byn.items():
                t = L ** (n + 1) * _q(c / (n + 1))
                out = t if out is None else out + t
            continue
        cs = {}
        for n, c in byn.items():
            for j in range(n + 1):
                cs[n - j] = cs.get(n - j, Fraction(0)) + c * (-1) ** j * Fraction(factorial(n), factorial(n - j)) / Fraction(m + 1) ** (j + 1)
        deg = max(cs)
        poly = [cs.get(i, Fraction(0)) for i in range(deg + 1)]
        (ints,), scale = _clear(poly)
        if not any(ints):
            continue
        body = None
        for i, c in enumerate(ints):
            if c == 0:
                continue
            t = number(c) if i == 0 else (L if i == 1 and c == 1 else (L ** i if c == 1 else number(c) * (L if i == 1 else L ** i)))
            body = t if body is None else body + t
        t = (x ** (m + 1) if m + 1 != 1 else x) * body
        if scale != 1:
            t = t * _q(scale)
        out = t if out is None else out + t
    return out


# ---------------------------------------------------------------------------------------------------------------
# products of powers of sin/cos, sinh/cosh

def _trig_term(term, x):
    """(coef, family, [(name, c, n)]) for coef * prod name(c x)^n, name in sin/cos (family 'T') or sinh/cosh ('H')."""
    coef, fam, facs = Fraction(1), None, []
    for fac in (term.args if term.kind == "mul" else (term,)):
        c = _rat(fac)
        if c is not None:
            coef *= c
            continue
        n, base = 1, fac
        if fac.kind == "pow":
            p = _rat(fac.args[1])
            if p is None or p.denominator != 1 or p < 1:
                return None
            n, base = int(p), fac.args[0]
        if base.kind != "call" or base.name not in ("sin", "cos", "sinh", "cosh"):
            return None
        f = "T" if base.name in ("sin", "cos") else "H"
        if fam not in (None, f):
            return None
        fam = f
        cc = _lin(base.args[0], x)
        if cc is None or cc == 0:
            return None
        facs.append((base.name, cc, n))
    return (coef, fam, facs) if facs else None


_ZERO = Fraction(0)


@lru_cache(maxsize=512)
def _unit_power(name, m, n):
    """The z-polynomial (dict k -> complex pair) of name(m t)^n with z = e^{i t} (sin, cos) or e^t (sinh, cosh)."""
    h = Fraction(1, 2)
    if name == "sin":
        unit = {m: (_ZERO, -h), -m: (_ZERO, h)}
    elif name == "cos":
        unit = {m: (h, _ZERO), -m: (h, _ZERO)}
    elif name == "sinh":
        unit = {m: (h, _ZERO), -m: (-h, _ZERO)}
    else:
        unit = {m: (h, _ZERO), -m: (h, _ZERO)}
    poly = {0: (Fraction(1), _ZERO)}
    for _ in range(n):
        poly = _pmul_z(poly, unit)
    return poly


def _pmul_z(p, q):
    new = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            t = _cmul(v1, v2)
            o = new.get(k1 + k2, (_ZERO, _ZERO))
            new[k1 + k2] = (o[0] + t[0], o[1] + t[1])
    return new


def _trig_part(parsed, x):
    const = Fraction(0)
    acc = {}            # (omega, k, kind) -> coefficient of the function in the INTEGRAND (kind in c, s)
    fam_of = {}
    for coef, fam, facs in parsed:
        om = Fraction(0)
        for _, c, _n in facs:
            om = Fraction(gcd(om.numerator * c.denominator, abs(c.numerator) * om.denominator),
                          om.denominator * c.denominator) if om else abs(c)
        # z-polynomial: dict k -> complex pair; one z factor per angle, z = e^{i om x} (T) or e^{om x} (H)
        poly = {0: (coef, Fraction(0))}
        for name, c, n in facs:
            poly = _pmul_z(poly, _unit_power(name, int(c / om), n))
        const += poly.get(0, (0, 0))[0]
        for k, v in poly.items():
            if k <= 0:
                continue
            w = poly.get(-k, (Fraction(0), Fraction(0)))
            if fam == "T":      # v z^k + conj(v) z^-k = 2 Re v cos(k t) - 2 Im v sin(k t)
                for kind, val in (("c", 2 * v[0]), ("s", -2 * v[1])):
                    if val:
                        key = (om, k, kind, fam)
                        acc[key] = acc.get(key, Fraction(0)) + val
            else:               # real coefficients c_k, c_-k: (c_k + c_-k) cosh + (c_k - c_-k) sinh
                for kind, val in (("c", v[0] + w[0]), ("s", v[0] - w[0])):
                    if val:
                        key = (om, k, kind, fam)
                        acc[key] = acc.get(key, Fraction(0)) + val
    out = None
    if const:
        out = _q(const) * x
    for (om, k, kind, fam), val in sorted(acc.items(), key=lambda kv: (kv[0][0] * kv[0][1], kv[0][2], kv[0][0])):
        if not val:
            continue
        a = _q(om * k) * x
        f = k * om
        if fam == "T":
            t = _q(val / f) * sin(a) if kind == "c" else _q(-val / f) * cos(a)
        else:
            t = _q(val / f) * sinh(a) if kind == "c" else _q(val / f) * cosh(a)
        out = t if out is None else out + t
    return out if out is not None else number(0)


# ---------------------------------------------------------------------------------------------------------------
# quadratic radicals

def _mono(term, x):
    c = Fraction(1)
    k = 0
    for fac in (term.args if term.kind == "mul" else (term,)):
        r = _rat(fac)
        if r is not None:
            c *= r
        elif fac == x:
            k += 1
        elif fac.kind == "pow" and fac.args[0] == x and _rat(fac.args[1]) is not None and _rat(fac.args[1]).denominator == 1:
            k += int(_rat(fac.args[1]))
        else:
            return None
    return c, k


def _quad(q, x):
    """(a, b, c) with q = a x^2 + b x + c (rational), else None."""
    co = [Fraction(0)] * 3
    for t in (q.args if q.kind == "add" else (q,)):
        m = _mono(t, x)
        if m is None or not 0 <= m[1] <= 2:
            return None
        co[m[1]] += m[0]
    return co[2], co[1], co[0]


def _ratsqrt(r: Fraction):
    """sqrt of a positive rational as Fraction when exact, else None."""
    from math import isqrt
    n, d = r.numerator, r.denominator
    a, b = isqrt(n), isqrt(d)
    return Fraction(a, b) if a * a == n and b * b == d else None


def _sq(r: Fraction) -> Expr:
    s = _ratsqrt(r)
    return _q(s) if s is not None else sqrt(_q(r))


def _div(num: Expr, r: Fraction) -> Expr:
    """num / sqrt(r) for a positive rational r."""
    s = _ratsqrt(r)
    if s is not None:
        return num * _q(1 / s)
    return num / sqrt(_q(r))


def _linsq(m, n, r, x):
    """(m x + n) / sqrt(r) for rational m, n and a positive rational r."""
    s = _ratsqrt(r)
    if s is not None:
        return _scaled([n / s, m / s], x)
    return (_q(m) * x + _q(n)) / sqrt(_q(r))


def _i0(a, b, c, qx, x):
    """int dx / sqrt(q), or None."""
    D = 4 * a * c - b * b
    if D == 0:
        return None
    lin = _q(2 * a) * x + _q(b)
    if a > 0 and D > 0:
        return _div(asinh(_linsq(2 * a, b, D, x)), a)
    if a > 0:
        s = _sq(a)
        arg = (x + _q(b / 2) if a == 1 else lin / (2 * s)) + sqrt(qx)
        return log(arg) if a == 1 else log(arg) / s
    if a < 0 and D < 0:
        return _div(asin(_linsq(-2 * a, -b, -D, x)), -a)
    return None


def _sqrt_part(parsed, x):
    groups = {}
    for coef, k, qx, p in parsed:
        groups.setdefault((qx, p), {})
        groups[(qx, p)][k] = groups[(qx, p)].get(k, Fraction(0)) + coef
    out = None
    for (qx, p), byk in groups.items():
        abc = _quad(qx, x)
        if abc is None or abc[0] == 0:
            return None
        a, b, c = abc
        byk = {k: v for k, v in byk.items() if v}
        if not byk:
            continue
        if -1 in byk:
            if set(byk) != {-1} or p != Fraction(-1, 2) or c == 0:
                return None
            D = 4 * a * c - b * b
            if c < 0:
                if b != 0 or a < 0:
                    return None
                s = _sq(-c)
                t = atan(sqrt(qx) / s) / s
            elif b == 0 and a > 0:
                s = _sq(c)
                t = -atanh(s / sqrt(qx)) / s
            elif D > 0:
                s = _sq(c)
                t = -atanh((_q(b) * x + _q(2 * c)) / (_q(2) * s * sqrt(qx))) / s
            else:
                return None
            t = t * _q(byk[-1])
        else:
            if not set(byk) <= {0, 1}:
                return None
            al, be = byk.get(1, Fraction(0)), byk.get(0, Fraction(0))
            kk = be - al * b / (2 * a)
            if p == Fraction(-1, 2):
                t = None
                if al:
                    t = _q(al / a) * sqrt(qx)
                if kk:
                    i0 = _i0(a, b, c, qx, x)
                    if i0 is None:
                        return None
                    u = i0 * _q(kk)
                    t = u if t is None else t + u
            else:
                t = None
                if al:
                    t = _q(al / (3 * a)) * qx ** rational(3, 2)
                if kk:
                    i0 = _i0(a, b, c, qx, x)
                    if i0 is None:
                        return None
                    J = _scaled([b / (4 * a), Fraction(1, 2)], x) * sqrt(qx) + i0 * _q((4 * a * c - b * b) / (8 * a))
                    u = J * _q(kk)
                    t = u if t is None else t + u
            if t is None:
                continue
        out = t if out is None else out + t
    return out


def _sqrt_parse(term, x):
    """(coef, k, q, p) for coef * x^k * q^p, p = +-1/2, k in -1, 0, 1; else None."""
    coef, k, qx, p = Fraction(1), 0, None, None
    for fac in (term.args if term.kind == "mul" else (term,)):
        r = _rat(fac)
        if r is not None:
            coef *= r
        elif fac == x:
            k += 1
        elif fac.kind == "pow":
            e = _rat(fac.args[1])
            if e is None:
                return None
            if fac.args[0] == x and e.denominator == 1:
                k += int(e)
            elif fac.args[0].kind == "add" and e in (Fraction(1, 2), Fraction(-1, 2)) and qx is None:
                qx, p = fac.args[0], e
            else:
                return None
        else:
            return None
    if qx is None or k not in (-1, 0, 1):
        return None
    return coef, k, qx, p


# ---------------------------------------------------------------------------------------------------------------
# polynomial times an inverse function of a linear argument, by parts

def _padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else Fraction(0)) + (q[i] if i < len(q) else Fraction(0)) for i in range(n)]


def _pmul(p, q):
    out = [Fraction(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def _compose(p, m, n):
    """p(m x + n) as a coefficient list in x."""
    out = [Fraction(0)]
    for c in reversed(p):
        out = _padd(_pmul(out, [n, m]), [c])
    return out


def _scaled(cs, x):
    """sum cs[i] x^i, with the common rational scale factored out as in Mathematica's (x^2 + 1) / 2."""
    if not any(cs):
        return None
    ints, scale = _clear(cs)
    body = _poly_expr(ints[0], x)
    return body if scale == 1 else body * _q(scale)


def _divmod2(R, e):
    """R = Quot (u^2 + e) + r1 u + r0 for e = +-1: (Quot, r1, r0)."""
    R = list(R)
    quot = [Fraction(0)] * max(1, len(R) - 2)
    for d in range(len(R) - 1, 1, -1):
        c = R[d]
        quot[d - 2] = c
        R[d] -= c
        R[d - 2] -= e * c
    R += [Fraction(0)] * (2 - len(R))
    return quot, R[1], R[0]


def _pint(p):
    return [Fraction(0)] + [c / (i + 1) for i, c in enumerate(p)]


def _by_parts(g, P, m, n, x):
    """int P(x) g(m x + n) dx with P a coefficient list (rational), or None."""
    Pu = _compose(P, 1 / m, -n / m)
    Pu = [c / m for c in Pu]
    R = _pint(Pu)
    ue = _q(m) * x + _q(n)
    if g == "log":
        S = [Fraction(0)] + [R[i] / i for i in range(1, len(R))]
        tl = _compose(S, m, n)
        tl[0] = Fraction(0)
        t = _scaled(tl, x)
        hx = _scaled(_compose(R, m, n), x)
        total = hx * log(ue) if hx is not None else None
        if t is not None:
            total = -t if total is None else total - t
        return total
    if g in ("atan", "atanh"):
        e = 1 if g == "atan" else -1
        quot, r1, r0 = _divmod2(R, Fraction(e))
        R = list(R)
        R[0] -= r0
        Q = _pint(quot)
        # int R/(1 + u^2) = int quot + r1/2 log(1 + u^2);  int R/(1 - u^2) = -int quot - r1/2 log(1 - u^2) (r0 = 0)
        tail = Q if g == "atan" else [-c for c in Q]
        logc = r1 / 2 if g == "atan" else -r1 / 2
        gx = atan(ue) if g == "atan" else atanh(ue)
        total = None
        hx = _scaled(_compose(R, m, n), x)
        if hx is not None:
            total = hx * gx
        tx = _compose(tail, m, n)
        tx[0] = Fraction(0)
        t = _scaled(tx, x)
        if t is not None:
            total = (-t) if total is None else total - t
        if logc:
            lg = log(expand(1 + ue ** 2)) if g == "atan" else log(expand(1 - ue ** 2))
            term = lg * _q(logc)
            total = (-term) if total is None else total - term
        return total
    eps = Fraction(-1) if g in ("asin", "acos") else Fraction(1)
    deg = len(R) - 1
    A = {0: [Fraction(0)], 1: [eps]}        # I_k = A_k(u) sqrt(1 + eps u^2) + gamma_k g0
    gam = {0: Fraction(1), 1: Fraction(0)}
    for k in range(2, deg + 1):
        t = [Fraction(0)] * (k - 1) + [Fraction(1)]
        A[k] = [eps * c / k for c in _padd(t, [-(k - 1) * c for c in A[k - 2]])]
        gam[k] = -eps * (k - 1) * gam[k - 2] / k
    g0 = sum((R[k] * gam[k] for k in range(deg + 1)), Fraction(0))
    R = list(R)
    R[0] -= g0
    At = [Fraction(0)]
    for k in range(deg + 1):
        At = _padd(At, [R[k] * c for c in A[k]])
    gx = {"asin": asin, "acos": acos, "asinh": asinh}[g](ue)
    rt = sqrt(expand(1 + eps * ue ** 2))
    hx = _scaled(_compose(R, m, n), x)
    ax = _scaled(_compose(At, m, n), x)
    total = hx * gx if hx is not None else None
    if ax is not None:
        term = ax * rt
        if g == "acos":
            total = term if total is None else total + term
        else:
            total = -term if total is None else total - term
    return total


def _parts_parse(term, x):
    """(coef, k, g, m, n) for coef x^k g(m x + n), k >= 0, else None."""
    coef, k, g = Fraction(1), 0, None
    for fac in (term.args if term.kind == "mul" else (term,)):
        r = _rat(fac)
        if r is not None:
            coef *= r
        elif fac == x:
            k += 1
        elif fac.kind == "pow" and fac.args[0] == x and _rat(fac.args[1]) is not None \
                and _rat(fac.args[1]).denominator == 1 and _rat(fac.args[1]) > 0:
            k += int(_rat(fac.args[1]))
        elif fac.kind == "call" and fac.name in ("atan", "atanh", "asin", "acos", "asinh", "log") and g is None:
            lin = _affine(fac.args[0], x)
            if lin is None or lin[0] == 0:
                return None
            g = (fac.name,) + lin
        else:
            return None
    return None if g is None else (coef, k, g[0], g[1], g[2])


def _affine(e, x):
    m, n = Fraction(0), Fraction(0)
    for t in (e.args if e.kind == "add" else (e,)):
        c = _rat(t)
        if c is not None:
            n += c
            continue
        l = _lin(t, x)
        if l is None:
            return None
        m += l
    return m, n


def _parts_part(parsed, x):
    groups = {}
    for coef, k, g, m, n in parsed:
        P = groups.setdefault((g, m, n), {})
        P[k] = P.get(k, Fraction(0)) + coef
    out = None
    for (g, m, n), P in groups.items():
        t = _by_parts(g, [P.get(i, Fraction(0)) for i in range(max(P) + 1)], m, n, x)
        if t is None:
            return None
        out = t if out is None else out + t
    return out




def fast_antiderivative(f: Expr, x: Expr):
    """An antiderivative of f in the classes of the module docstring, or None (not checked here)."""
    try:
        terms = _terms(f)
        parsed = [_parse(t, x) for t in terms]
        if parsed and not any(p is None for p in parsed):
            has_log = any(p[5] for p in parsed)
            has_exp = any(p[2] != 0 or p[3] for p in parsed)
            if has_log and not has_exp and all(p[3] is None for p in parsed):
                return _log_part(parsed, x)
            if not has_log and has_exp and all(p[1] >= 0 for p in parsed):
                return _expo_part(parsed, x)
            return None
        tp = [_trig_term(t, x) for t in terms]
        if all(p is not None for p in tp):
            return _trig_part(tp, x)
        sp = [_sqrt_parse(t, x) for t in terms]
        if all(p is not None for p in sp):
            return _sqrt_part(sp, x)
        pp = [_parts_parse(t, x) for t in terms]
        if all(p is not None for p in pp):
            return _parts_part(pp, x)
    except (ArithmeticError, ValueError, TypeError, AttributeError, KeyError, IndexError):
        return None
    return None


_POINTS = [Fraction(p, q) for p, q in ((1, 3), (2, 5), (3, 7), (5, 4), (7, 3), (11, 5), (1, 7), (9, 2), (-1, 3), (-2, 5),
                                       (-5, 4), (3, 10), (-3, 7), (4, 3), (13, 6), (-7, 3), (1, 9), (17, 8))]


def numeric_check(F: Expr, f: Expr, x: Expr, digits: int = 30, need: int = 6, points=None) -> bool:
    """dF/dx = f at >= ``need`` rational points where both sides are real (certified balls: |dF - f| < 1e-20)."""
    from decimal import Decimal
    from .api import diff, evaluate, substitute
    d = diff(F, x)
    ok = 0
    for p in (points or _POINTS):
        pe = _q(p)
        try:
            a = Decimal(str(evaluate(substitute(d, {x: pe}), backend="arb", digits=digits)))
            b = Decimal(str(evaluate(substitute(f, {x: pe}), backend="arb", digits=digits)))
        except Exception:  # noqa: BLE001 - outside the real domain of this point
            continue
        if abs(a - b) > Decimal("1e-20") * (1 + abs(b)):
            return False
        ok += 1
        if ok >= need:
            return True
    return False


# ---------------------------------------------------------------------------------------------------------------
# exact verification of antiderivatives with square roots (wave 9, W9-3)
#
# d/dx F - f is evaluated in the field K = Q(x)(sqrt g_1, ..., sqrt g_k, sqrt p_1, ..., sqrt p_l, i) and its Laurent
# polynomial ring K[T_1^+-1, ...]: g_j are pairwise coprime squarefree primitive integer polynomials, p_j primes, and the
# T_j every other subexpression (transcendental heads, parameters, unreduced powers) taken as an independent
# indeterminate. The products of distinct generators are a basis of K over Q(x) (distinct primes have independent square
# roots; a product of coprime squarefree non-constant polynomials is not a constant times a square in Qbar(x)), so an
# element is zero exactly when every coordinate, a polynomial in Z[x], is zero: A + B sqrt(q) = 0 iff A = B = 0. A zero
# with the T_j as indeterminates is zero for any values of them, so the test is sound; a nonzero answer only means
# "not proved" (relations between the T_j are not used) and the caller falls back to the certified numeric check.
# Branches: every square root sqrt(R) met (R in Q(x)) is written as sigma s W prod sqrt(g_j) prod sqrt(p_j) [i] / D with
# R = c W^2 prod g_j / D^2; the sign sigma is fixed at a rational point x0 where every radicand is positive, so the
# identity is proved on the real interval around x0 where all radicals are real and analytic, hence (analytic
# continuation) on its whole component of the real domain. The check is repeated at the sample points whose sign
# pattern differs (other components). Exactly the scope of the numeric check (points where both sides are real), but a
# proof.

class _NoProof(Exception):
    pass


class _Retry(Exception):
    """x0 is unusable: poly must be positive there (a radicand) or nonzero (a sign that was needed)."""
    def __init__(self, poly, positive=True):
        super().__init__()
        self.poly, self.positive = poly, positive


def _ptrim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def _padd_i(p, q):
    if len(p) < len(q):
        p, q = q, p
    out = list(p)
    for i, c in enumerate(q):
        out[i] += c
    return _ptrim(out)


def _pmul_i(p, q):
    if not p or not q:
        return []
    if len(p) == 1:
        a = p[0]
        return [a * c for c in q]
    if len(q) == 1:
        b = q[0]
        return [b * c for c in p]
    out = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return out


def _peval(p, r: Fraction):
    """d^deg p(n/d) for r = n/d (d > 0): an integer with the sign of p(r)."""
    n, d = r.numerator, r.denominator
    if d == 1:
        v = 0
        for c in reversed(p):
            v = v * n + c
        return v
    v, dk = 0, 1
    for c in reversed(p):
        v = v * n + c * dk
        dk *= d
    return v


def _psign(p, r):
    v = _peval(p, r)
    if v == 0:
        raise _Retry(p, False)
    return 1 if v > 0 else -1


def _pcontent(p):
    g = 0
    for c in p:
        g = gcd(g, c)
    return g or 1


def _qdivmod(a, b):
    """Division of Fraction coefficient lists (b nonzero)."""
    a = list(a)
    q = [Fraction(0)] * max(1, len(a) - len(b) + 1)
    lb = b[-1]
    while len(a) >= len(b) and any(a):
        c = a[-1] / lb
        k = len(a) - len(b)
        q[k] = c
        for i, bc in enumerate(b):
            a[i + k] -= c * bc
        a.pop()
        while a and a[-1] == 0:
            a.pop()
    return q, a


def _qgcd(a, b):
    a, b = [Fraction(c) for c in a], [Fraction(c) for c in b]
    while b and any(b):
        _, r = _qdivmod(a, b)
        a, b = b, r
    return [c / a[-1] for c in a] if a else [Fraction(1)]


def _prim(p):
    """Primitive integer polynomial with a positive leading coefficient from a Fraction/int list."""
    den = 1
    for c in p:
        den = den * Fraction(c).denominator // gcd(den, Fraction(c).denominator)
    q = [int(Fraction(c) * den) for c in p]
    g = _pcontent(q)
    q = [c // g for c in q]
    return q if q[-1] > 0 else [-c for c in q]


def _pdiv_exact(a, b):
    """a / b in Z[x] for b primitive, or None."""
    q, r = _qdivmod([Fraction(c) for c in a], [Fraction(c) for c in b])
    if r and any(r):
        return None
    if any(c.denominator != 1 for c in q):
        return None
    return _ptrim([int(c) for c in q])


def _squarefree(p):
    """Yun: [(a_1, 1), (a_2, 2), ...] with p = unit * prod a_i^i, a_i primitive with positive leading coefficient."""
    f = [Fraction(c) for c in p]
    df = [i * c for i, c in enumerate(f)][1:]
    out = []
    a0 = _qgcd(f, df)
    b, _ = _qdivmod(f, a0)
    c, _ = _qdivmod(df, a0)
    i = 1
    while len(b) > 1:
        db = [k * v for k, v in enumerate(b)][1:]
        d = _padd_q(c, [-v for v in db])
        a = _qgcd(b, d)
        if len(a) > 1:
            out.append((_prim(a), i))
        b, _ = _qdivmod(b, a)
        c, _ = _qdivmod(d, a)
        i += 1
    return out


def _padd_q(p, q):
    n = max(len(p), len(q))
    out = [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]
    while out and out[-1] == 0:
        out.pop()
    return out


def _int_sqfree(n):
    """(s, primes) with n = s^2 prod primes (n > 0), or None when n has a large cofactor."""
    s, primes = 1, []
    p = 2
    while p * p <= n and p < 10000:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            s *= p ** (e // 2)
            if e % 2:
                primes.append(p)
        p += 1 if p == 2 else 2
    if n > 1:
        from math import isqrt
        r = isqrt(n)
        if r * r == n:
            s *= r
        elif n < 10 ** 8 or p * p > n:
            primes.append(n)
        else:
            return None
    return s, primes


_ONE = ()


class _AlgField:
    """Elements: (terms, den) with terms {(gen mask, T monomial): integer polynomial} and den an integer polynomial."""

    def __init__(self, x, x0):
        self.x, self.x0 = x, x0
        self.vals = []            # square of each generator: int (prime or -1) or integer polynomial (list)
        self.const = {}           # prime or -1 -> bit
        self.polys = []           # (poly, bit) of the polynomial generators
        self.tids = {}
        self.positive = set()     # indeterminates that stand for positive reals (pi, e, exp of a real function)
        self.signs = []           # polynomials whose sign at x0 was used
        self.memo = {}

    # generators -------------------------------------------------------------------------------------------------
    def _gen(self, val):
        self.vals.append(val)
        return 1 << (len(self.vals) - 1)

    def _cbit(self, n):
        b = self.const.get(n)
        if b is None:
            b = self.const[n] = self._gen(n)
        return b

    def _sign(self, p):
        self.signs.append(p)
        return _psign(p, self.x0)

    # arithmetic ---------------------------------------------------------------------------------------------------
    @staticmethod
    def num(c: Fraction):
        return ({(0, _ONE): [c.numerator]}, [c.denominator]) if c else ({}, [1])

    def add(self, a, b):
        ta, da = a
        tb, db = b
        if not ta:
            return b
        if not tb:
            return a
        if da == db:
            out = dict(ta)
            for k, v in tb.items():
                w_ = _padd_i(out[k], v) if k in out else v
                if w_:
                    out[k] = w_
                else:
                    del out[k]
            return self._norm(out, da)
        out = {k: _pmul_i(v, db) for k, v in ta.items()}
        for k, v in tb.items():
            w_ = _pmul_i(v, da)
            w_ = _padd_i(out[k], w_) if k in out else w_
            if w_:
                out[k] = w_
            else:
                out.pop(k, None)
        return self._norm(out, _pmul_i(da, db))

    def neg(self, a):
        return {k: [-c for c in v] for k, v in a[0].items()}, a[1]

    @staticmethod
    def _tmul(s, t):
        if not s:
            return t
        if not t:
            return s
        d = dict(s)
        for k, e in t:
            e2 = d.get(k, 0) + e
            if e2:
                d[k] = e2
            else:
                del d[k]
        return tuple(sorted(d.items()))

    def mul(self, a, b):
        ta, da = a
        tb, db = b
        if not ta or not tb:
            return {}, [1]
        out = {}
        vals = self.vals
        for (ma, sa), pa in ta.items():
            for (mb, sb), pb in tb.items():
                p = _pmul_i(pa, pb)
                common = ma & mb
                while common:
                    low = common & -common
                    v = vals[low.bit_length() - 1]
                    p = [v * c for c in p] if isinstance(v, int) else _pmul_i(p, v)
                    common ^= low
                key = (ma ^ mb, self._tmul(sa, sb))
                if key in out:
                    p = _padd_i(out[key], p)
                    if p:
                        out[key] = p
                    else:
                        del out[key]
                else:
                    out[key] = p
        return self._norm(out, _pmul_i(da, db))

    @staticmethod
    def _norm(terms, den):
        g = _pcontent(den)
        if g != 1:
            for v in terms.values():
                g = gcd(g, _pcontent(v))
                if g == 1:
                    break
        if den[-1] < 0:
            g = -g
        if g != 1:
            terms = {k: [c // g for c in v] for k, v in terms.items()}
            den = [c // g for c in den]
        return terms, den

    def inv(self, a):
        terms, den = a
        if not terms:
            raise ZeroDivisionError
        mask = 0
        for m, _ in terms:
            mask |= m
        mult = ({(0, _ONE): [1]}, [1])
        cur = a
        while mask:
            low = mask & -mask
            conj = ({k: ([-c for c in v] if k[0] & low else v) for k, v in cur[0].items()}, cur[1])
            cur = self.mul(cur, conj)
            mult = self.mul(mult, conj)
            mask ^= low
        if len(cur[0]) != 1:
            raise _NoProof("denominator with transcendental terms")
        (m, s), p = next(iter(cur[0].items()))
        if m:
            raise _NoProof("norm")
        sinv = tuple((k, -e) for k, e in s)
        return self.mul(mult, ({(0, sinv): cur[1]}, p))

    def power(self, a, n):
        if n < 0:
            a, n = self.inv(a), -n
        out = None
        while n:
            if n & 1:
                out = a if out is None else self.mul(out, a)
            n >>= 1
            if n:
                a = self.mul(a, a)
        return out if out is not None else ({(0, _ONE): [1]}, [1])

    def trans(self, key, e=1):
        t = self.tids.get(key)
        if t is None:
            t = self.tids[key] = len(self.tids)
            if isinstance(key, Expr) and key.kind == "constant" and str(key) in ("pi", "E", "e"):
                self.positive.add(t)
        return {(0, ((t, e),)): [1]}, [1]

    # square roots ---------------------------------------------------------------------------------------------------
    def sqrt(self, r):
        """sqrt(r) for r in Q(x) (principal branch, near x0), or None when r is not in Q(x)."""
        terms, den = r
        if not terms:
            return r
        if len(terms) == 1:                         # c T^k with T standing for positive values (pi, exp of a real):
            (m, tm), num = next(iter(terms.items()))     # sqrt(c T^k) = sqrt(c) T^(k/2), T^q -> v^q a homomorphism
            if not m and tm and all(t in self.positive for t, _ in tm):
                root = self.sqrt(({(0, _ONE): num}, den))
                if root is None:
                    return None
                half = tuple((t, Fraction(e) / 2) for t, e in tm)
                return {(k[0], self._tmul(k[1], half)): v for k, v in root[0].items()}, root[1]
        if len(terms) != 1 or (0, _ONE) not in terms:
            return None
        num = terms[(0, _ONE)]
        P = _pmul_i(num, den)
        if _peval(P, self.x0) <= 0:
            raise _Retry(P)
        self.signs.append(P)
        cont = _pcontent(P) * (1 if P[-1] > 0 else -1)
        prim = [c // cont for c in P]
        Wp = [1]
        bits = 0
        m = 1 if cont < 0 else 0
        for g, bit in self.polys:
            e = 0
            while len(prim) > 1:
                q = _pdiv_exact(prim, g)
                if q is None:
                    break
                prim, e = q, e + 1
            if e:
                Wp = _pmul_i(Wp, [1] if e < 2 else _ppow(g, e // 2))
                if e % 2:
                    bits |= bit
                    if self._sign(g) < 0:
                        m += 1
        if len(prim) > 1:
            parts = _squarefree(prim)
            odd = [1]
            unit = list(prim)
            for a_, i in parts:
                if i // 2:
                    Wp = _pmul_i(Wp, _ppow(a_, i // 2))
                if i % 2:
                    odd = _pmul_i(odd, a_)
                unit = _pdiv_exact(unit, _ppow(a_, i))
                if unit is None:
                    raise _NoProof("squarefree")
            if unit != [1]:                 # primitive factors with positive leading coefficients
                raise _NoProof("squarefree unit")
            if len(odd) > 1:
                for g, _ in self.polys:
                    if len(_qgcd(odd, g)) > 1:
                        raise _NoProof("generators not coprime")
                bit = self._gen(odd)
                self.polys.append((odd, bit))
                bits |= bit
                if self._sign(odd) < 0:
                    m += 1
        sq = _int_sqfree(abs(cont))
        if sq is None:
            raise _NoProof("large constant")
        s, primes = sq
        for p in primes:
            bits |= self._cbit(p)
        if cont < 0:
            bits |= self._cbit(-1)
        # P > 0 at x0, so m (the number of factors i at x0) is even: sqrt(P) = sign(W) (-1)^(m/2) s W prod(generators),
        # and sqrt(R) = sqrt(P) sign(D) / D
        sigma = (self._sign(Wp) if len(Wp) > 1 else 1) * (-1 if (m // 2) % 2 else 1) * \
            (self._sign(den) if len(den) > 1 else (1 if den[0] > 0 else -1))
        return {(bits, _ONE): [sigma * s * c for c in Wp]}, den

    # expressions ----------------------------------------------------------------------------------------------------
    def ev(self, e):
        hit = self.memo.get(e)
        if hit is not None:
            return hit
        k = e.kind
        if e == self.x:
            out = {(0, _ONE): [0, 1]}, [1]
        elif k == "number":
            c = _rat(e)
            if c is not None:
                out = self.num(c)
            else:
                from .api import im, re
                a, b = _rat(re(e)), _rat(im(e))
                if a is None or b is None:
                    raise _NoProof("number")
                out = self.add(self.num(a), ({(self._cbit(-1), _ONE): [b.numerator]}, [b.denominator]) if b else ({}, [1]))
        elif k == "add":
            out = None
            for a in e.args:
                v = self.ev(a)
                out = v if out is None else self.add(out, v)
        elif k == "mul":
            out = None
            for a in e.args:
                v = self.ev(a)
                out = v if out is None else self.mul(out, v)
        elif k == "pow":
            r = _rat(e.args[1])
            if r is not None and r.denominator == 1:
                out = self.power(self.ev(e.args[0]), int(r))
            elif r is not None and r.denominator == 2:
                base = self.ev(e.args[0])
                s = self.sqrt(base)
                out = self.power(s, r.numerator) if s is not None else self.trans(("sqrt", e.args[0]), r.numerator)
            else:
                out = self.trans(e)
        elif k == "call" and e.name in _EXP_HEADS and len(e.args) == 1:
            out = self._expform(e)
        else:
            out = self.trans(e)
        self.memo[e] = out
        return out

    def _expform(self, e):
        """exp, sin, cos, sinh, cosh of an argument a in Q(x): a = q m with m a normalised rational function and
        q rational, through Z = exp(m) or exp(i m) taken as an indeterminate with rational exponents (the monomial
        Z^q stands for exp(q m) or exp(i q m): a homomorphism of the group Q, so the zero test stays sound)."""
        terms, den = self.ev(e.args[0])
        if not terms or len(terms) != 1 or (0, _ONE) not in terms:
            return self.trans(e)
        num = terms[(0, _ONE)]
        cn, cd = _pcontent(num) * (1 if num[-1] > 0 else -1), _pcontent(den) * (1 if den[-1] > 0 else -1)
        m = (tuple(c // cn for c in num), tuple(c // cd for c in den))
        q = Fraction(cn, cd)
        name = e.name
        if name in ("exp", "sinh", "cosh"):
            Z = ("exp", m)
            if name == "exp":
                return self._mono(Z, q)
            a, b = self._mono(Z, q), self._mono(Z, -q)
            return self.mul(self.add(a, b if name == "cosh" else self.neg(b)), self.num(Fraction(1, 2)))
        Z = ("expi", m)
        a, b = self._mono(Z, q), self._mono(Z, -q)
        if name == "cos":
            return self.mul(self.add(a, b), self.num(Fraction(1, 2)))
        # sin = (Z^q - Z^-q) / (2 i) = -i (Z^q - Z^-q) / 2
        mi = ({(self._cbit(-1), _ONE): [-1]}, [2])
        return self.mul(self.add(a, self.neg(b)), mi)

    def _mono(self, key, q):
        t = self.tids.get(key)
        if t is None:
            t = self.tids[key] = len(self.tids)
            if key[0] == "exp":
                self.positive.add(t)
        return {(0, ((t, q),)): [1]}, [1]


def _ppow(p, n):
    out = [1]
    for _ in range(n):
        out = _pmul_i(out, p)
    return out


EXACT_STATS = {"exact": 0, "numeric": 0}
_EXP_HEADS = ("exp", "sin", "cos", "sinh", "cosh")


def exact_check(F: Expr, f: Expr, x: Expr, points=None):
    """True when d/dx F = f is proved exactly in Q(x)(square roots)[T] (module comment above) on every component of
    the real domain met by the sample points, None when this test does not apply (the caller checks numerically)."""
    from .api import diff
    return exact_zero(diff(F, x), x, points, f)


def exact_zero(e: Expr, x: Expr, points=None, minus=None):
    """True when e (minus ``minus``) is proved to vanish identically in x near the sample points where all its square
    roots are real (the field Q(x)(square roots)[T] of the comment above), None when the proof does not apply."""
    pts = list(points or _POINTS)
    avoid = []                    # (poly, positive?) constraints learnt from aborted runs
    done = []                     # sign patterns already proved
    tries = 0
    while pts and tries < 8:
        x0 = pts.pop(0)
        if any(_peval(p, x0) <= 0 if pos else _peval(p, x0) == 0 for p, pos in avoid):
            continue
        if done:
            pat = _pattern(done[0][0], x0)
            if pat is None or any(pat == pd for _, pd in done):
                continue
        tries += 1
        K = _AlgField(x, x0)
        try:
            z = K.ev(e)
            if minus is not None:
                z = K.add(z, K.neg(K.ev(minus)))
        except _Retry as r:
            avoid.append((r.poly, r.positive))
            continue
        except (_NoProof, ZeroDivisionError, ArithmeticError, TypeError, ValueError):
            return None
        if z[0]:
            return None
        signs = K.signs
        done.append((signs, tuple(_peval(p, x0) > 0 for p in signs)))
    return True if done else None


def _pattern(signs, x0):
    out = []
    for p in signs:
        v = _peval(p, x0)
        if v == 0:
            return None
        out.append(v > 0)
    return tuple(out)
