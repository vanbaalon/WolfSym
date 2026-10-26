"""Contour integration for definite integrals (integration plan D4).

- Real line: f = sum_k R_k(x) exp(I k x) with rational R_k and real k (sin, cos and exp(I k x) are split
  into exponentials). Each piece is closed in the half plane where exp(I k x) decays (Jordan's lemma for
  k != 0, deg R_0 <= -2 for k = 0). Poles on the real axis are passed by the average of the contours just
  above and just below the axis: the result is the integral when f is regular there and its Cauchy principal
  value when f has simple poles there (flagged; double poles diverge and are refused).
- (0, oo): even integrands as half the real line; x^s R(x) (s not an integer) by the keyhole contour,
  int_0^oo x^(a-1) R = pi/sin(pi a) sum Res (-z)^(a-1) R; with log(x)^n by differentiating in a;
  R(x) log(x)^n (and R alone) from the residues of R(z) log(-z)^(n+1).
- A period of a rational function of sin(k t), cos(k t) (integer k): z = exp(I t), the residues inside the
  unit circle; half a period for even integrands.

Parameters are allowed: which half plane (or side of the unit circle) a root lies in is decided at the
sample point of the parameters, and recorded as a condition (the result is piecewise in it unless an
assumption was given).
"""

from __future__ import annotations

import math
from fractions import Fraction

from . import api
from .api import I, diff, exp, expand, fraction, log, number, pi, rational, substitute, together
from .trig import exp_to_trig, trig_to_exp
from .definite import (NotApplicable, calls, depends, factors, intvalue, isinf, isrational, numval, pcoeffs,
                       ratvalue, roots, simp, terms)

__all__ = ["residueIntegral", "fourierParts"]

_TRIG = ("sin", "cos", "tan", "sinh", "cosh", "tanh", "cot", "sec", "csc")


def _logc(c):
    from .hyperint import _logc as lc
    return lc(c)


def _powc(c, e):
    """c^e with the principal branch: exp(e log c), exact for Gaussian rational c and numeric e."""
    v = exp(e * _logc(c))
    if not _fsyms(e):
        try:
            v = exp_to_trig(v)
        except Exception:  # noqa: BLE001
            pass
    return v


def _fsyms(e):
    return api.free_symbols(e) if isinstance(e, api.Expr) else set()


# ---------------------------------------------------------------------------------------------- pieces


def fourierParts(f, x):
    """{k: R_k} with f = sum R_k(x) exp(I k x) (R_k rational in x, k free of x), or None."""
    g = trig_to_exp(f) if calls(f, _TRIG) else f
    g = expand(g)
    out = {}
    for t in terms(g):
        slope, rat, const = number(0), number(1), number(0)
        for fac in factors(t):
            base, n = fac, 1
            if fac.kind == "pow" and fac.args[0].kind == "call" and fac.args[0].name == "exp" and \
                    intvalue(fac.args[1]) is not None:
                base, n = fac.args[0], intvalue(fac.args[1])
            if base.kind == "call" and base.name == "exp" and depends(base, x):
                arg = expand(base.args[0] * n)
                sl = together(diff(arg, x))
                if depends(sl, x):
                    return None
                slope = slope + sl
                const = const + together(arg - sl * x)
            elif isrational(fac, x):
                rat = rat * fac
            else:
                return None
        k = together(slope / I)
        k = simp(k)
        coef = rat * exp(const) if const != 0 else rat
        out[k] = out.get(k, number(0)) + coef
    return {k: together(v) for k, v in out.items() if together(v) != 0}


def _rational_parts(R, x):
    n, d = fraction(together(R))
    dc = pcoeffs(d, x)
    lc = dc[max(dc)]
    rts = roots(d, x)
    if rts is None:
        raise NotApplicable("residues: roots not in radicals")
    return n, d, lc, rts


def _residue(n, lc, rts, i, extra, x, order=None):
    """Res at rts[i] of n/(lc prod (x - r)^m) * extra, or the Laurent coefficient of (x - r)^(-order)."""
    r, m = rts[i]
    rest = lc
    for j, (q, mq) in enumerate(rts):
        if j != i:
            rest = rest * (x - q) ** mq
    h = n / rest * extra
    l = 1 if order is None else order
    j = m - l
    if j < 0:
        return number(0)
    g = h
    for _ in range(j):
        g = diff(g, x)
    v = substitute(g, {x: r}) / math.factorial(j)
    return simp(v)


def _degree_gap(R, x):
    n, d = fraction(together(R))
    nc, dc = pcoeffs(n, x), pcoeffs(d, x)
    if not nc:
        return 10 ** 6
    return max(dc) - max(nc)


# ---------------------------------------------------------------------------------------------- real line


def _realline(prob, f):
    x = prob.x
    parts = fourierParts(f, x)
    if not parts:
        return None
    total = number(0)
    real_poles = {}                                  # numeric key -> exact root
    for k, R in parts.items():
        sk = prob.sign(k) if k != 0 else 0
        gap = _degree_gap(R, x)
        if (sk == 0 and gap < 2) or gap < 1:
            raise NotApplicable("residues: no decay on the arcs")
        n, d, lc, rts = _rational_parts(R, x)
        extra = exp(I * k * x) if k != 0 else number(1)
        SU = SL = SR = number(0)
        for i, (r, m) in enumerate(rts):
            side = prob.sign(_im(r, prob))
            res = _residue(n, lc, rts, i, extra, x)
            if side > 0:
                SU = SU + res
            elif side < 0:
                SL = SL + res
            else:
                SR = SR + res
                real_poles.setdefault(_key(r, prob), r)
        if sk >= 0:
            total = total + 2 * pi * I * SU + pi * I * SR
        else:
            total = total - 2 * pi * I * SL - pi * I * SR
    pv = []
    for r in real_poles.values():
        lead = _laurent_total(parts, x, r, prob)
        if lead is None:
            return None
        if not (isinstance(lead, int) and lead == 0):
            pv.append((r, lead))
    if pv:
        prob.pv = pv
    return total


def _im(r, prob):
    """Im r, written without im() when the parameters may be taken real (checked at the sample)."""
    from .definite import rewrite

    def conj(n):
        if n.kind == "number":
            return api.re(n) - I * api.im(n)
        return n
    if not (api.free_symbols(r) & prob.params):
        return api.im(r)
    try:
        cand = simp((r - rewrite(r, conj)) / (2 * I))
        v1, v2 = numval(cand, prob.sample), numval(api.im(r), prob.sample)
        if abs(v1 - v2) < 1e-12 * max(1.0, abs(v2)):
            return cand
    except Exception:  # noqa: BLE001
        pass
    return api.im(r)


def _key(r, prob):
    v = numval(r, prob.sample)
    return (round(v.real, 9), round(v.imag, 9))


def _laurent_total(parts, x, r, prob):
    """The residue of f = sum R_k exp(I k x) at the real point r when its pole there is simple (0 when f is
    regular there); None when the pole has order >= 2 (divergent)."""
    from .definite import iszero
    m = 0
    data = []
    for k, R in parts.items():
        n, d, lc, rts = _rational_parts(R, x)
        for i, (q, mq) in enumerate(rts):
            if _key(q, prob) == _key(r, prob):
                data.append((n, lc, rts, i, exp(I * k * x) if k != 0 else number(1)))
                m = max(m, mq)
    for order in range(m, 0, -1):
        c = sum((_residue(n, lc, rts, i, ex, x, order) for n, lc, rts, i, ex in data), number(0))
        if order >= 2 and not iszero(c, prob.sample):
            from .definite import Divergent
            raise Divergent(f"the integrand has a pole of order {order} on the real axis at x = {r}: the integral "
                            "diverges (it has no principal value)")
        if order == 1:
            c = simp(c)
            return None if c is None else (0 if iszero(c, prob.sample) else c)
    return 0


# ---------------------------------------------------------------------------------------------- half line


def _even(f, x, prob) -> bool:
    try:
        if together(substitute(f, {x: -x}) - f) == 0:
            return True
    except Exception:  # noqa: BLE001
        pass
    try:
        for x0 in (rational(37, 100), rational(13, 10), rational(29, 10)):
            s = {**prob.sample, x: x0}
            v1, v2 = numval(f, s), numval(substitute(f, {x: -x}), s)
            if abs(v1 - v2) > 1e-12 * max(1.0, abs(v1)):
                return False
        return True
    except Exception:  # noqa: BLE001
        return False


def _keyhole_parts(f, x):
    """{(s, n): R} with f = sum x^s log(x)^n R(x), s a rational in [0, 1), or None."""
    from fractions import Fraction
    out = {}
    for t in terms(expand(f)):
        s, n, rat = Fraction(0), 0, number(1)
        for fac in factors(t):
            base, e = (fac.args[0], fac.args[1]) if fac.kind == "pow" else (fac, number(1))
            if base == x and ratvalue(e) is not None:
                s += ratvalue(e)
            elif base.kind == "call" and base.name == "log" and base.args[0] == x and intvalue(e) is not None \
                    and intvalue(e) > 0:
                n += intvalue(e)
            elif isrational(fac, x):
                rat = rat * fac
            else:
                return None
        whole = math.floor(s)
        frac = s - whole
        rat = rat * x ** whole
        key = (frac, n)
        out[key] = out.get(key, number(0)) + rat
    return {k: together(v) for k, v in out.items() if together(v) != 0}


def _binomial_moment(prob, f):
    """int_0^oo c x^p/(x^n + b) dx = c b^((p + 1)/n - 1) pi/(n sin(pi (p + 1)/n)) for b > 0 and 0 < p + 1 < n
    (G&R 3.241.2): the direct formula instead of n residues in radicals."""
    x = prob.x
    num, den = fraction(together(f))
    if depends(den, x) is False:
        return None
    try:
        dc = pcoeffs(den, x)
    except Exception:  # noqa: BLE001
        return None
    if set(dc) - {0} == set() or len([k for k in dc if dc[k] != 0]) != 2 or 0 not in dc:
        return None
    n = max(dc)
    lc, b0 = dc[n], dc[0]
    # numerator: c x^p (a monomial)
    numx = [fac for fac in factors(num) if depends(fac, x)]
    c = together(num / numx[0]) if len(numx) == 1 else (num if not numx else None)
    if c is None or depends(c, x):
        return None
    if numx:
        m = numx[0]
        if m == x:
            p = Fraction(1)
        elif m.kind == "pow" and m.args[0] == x and ratvalue(m.args[1]) is not None:
            p = ratvalue(m.args[1])
        else:
            return None
    else:
        p = Fraction(0)
    q = (p + 1) / n
    if not (0 < q < 1):
        return None
    bb = together(b0 / lc)
    if prob.sign(bb) <= 0:
        return None
    qe = rational(q.numerator, q.denominator)
    return simp(c / lc * bb ** (qe - 1) * pi / (n * api.sin(pi * qe)))


def _halfline(prob, f):
    x = prob.x
    parts = _keyhole_parts(f, x)
    if not parts:
        return None
    total = number(0)
    cache = {}
    for (s, n), R in parts.items():
        if s == 0:
            total = total + _log_moment(prob, R, n, cache)
        else:
            total = total + _power_moment(prob, R, s, n)
    return total


def _check_no_positive_poles(prob, rts):
    for r, m in rts:
        v = numval(r, prob.sample)
        if abs(v.imag) < 1e-14 and v.real >= -1e-14:
            raise NotApplicable("keyhole: a pole on [0, oo)")


def _power_moment(prob, R, s, n):
    """int_0^oo x^s log(x)^n R(x) for a non-integer rational s."""
    x = prob.x
    num, den = fraction(together(R))
    dc = pcoeffs(den, x)
    p = min(dc)                                       # pole order at 0: x^s R = x^(s - p) (x^p R)
    R0 = together(R * x ** p)
    a0 = rational(s.numerator, s.denominator) - p + 1
    nn, d, lc, rts = _rational_parts(R0, x)
    _check_no_positive_poles(prob, rts)
    if n == 0:
        tot = number(0)
        for i, (r, m) in enumerate(rts):
            if m == 1:
                tot = tot + _residue(nn, lc, rts, i, number(1), x) * _powc(together(-r), a0 - 1)
            else:
                tot = tot + _residue(nn, lc, rts, i, exp((a0 - 1) * log(-x)), x)
        return pi / api.sin(pi * a0) * tot
    asym = api.symbol("keyholea")
    tot = number(0)
    for i, (r, m) in enumerate(rts):
        extra = exp((asym - 1) * log(-x))
        tot = tot + _residue(nn, lc, rts, i, extra, x)
    F = pi / api.sin(pi * asym) * tot
    for _ in range(n):
        F = diff(F, asym)
    return substitute(F, {asym: a0})


def _log_moment(prob, R, n, cache):
    """int_0^oo R(x) log(x)^n from the residues of R(z) log(-z)^(n + 1) (log(-z) principal, cut on (0, oo))."""
    x = prob.x
    key = (R, n)
    if key in cache:
        return cache[key]
    nn, d, lc, rts = _rational_parts(R, x)
    _check_no_positive_poles(prob, rts)
    if _degree_gap(R, x) < 2:
        raise NotApplicable("keyhole: no decay")
    S = number(0)
    for i, (r, m) in enumerate(rts):
        if m == 1:
            res = _residue(nn, lc, rts, i, number(1), x) * _logc(together(-r)) ** (n + 1)
        else:
            res = _residue(nn, lc, rts, i, log(-x) ** (n + 1), x)
        S = S + res
    # 2 pi I S = sum_{j odd} -2 C(n+1, j) (I pi)^j I_{n+1-j}
    acc = 2 * pi * I * S
    for j in range(3, n + 2, 2):
        acc = acc + 2 * math.comb(n + 1, j) * (I * pi) ** j * _log_moment(prob, R, n + 1 - j, cache)
    val = acc / (-2 * (n + 1) * I * pi)
    cache[key] = val
    return val


# ---------------------------------------------------------------------------------------------- periods


def _period(prob, f, a, b):
    """int over a period [a, a + 2 pi] (or half of a symmetric period for even integrands)."""
    x = prob.x
    if any(depends(c.args[0], x) and not _integer_multiple(c.args[0], x) for c in calls(f, _TRIG + ("exp",))):
        return None
    z = api.symbol("contourz")
    g = trig_to_exp(f)

    from .definite import rewrite

    def fn(nd):
        if nd.kind == "call" and nd.name == "exp" and depends(nd, x):
            k = together(diff(nd.args[0], x) / I)
            kk = intvalue(k)
            c = together(nd.args[0] - I * k * x)
            if kk is None or depends(c, x):
                raise NotApplicable("period: not a trigonometric polynomial argument")
            return z ** kk * (exp(c) if c != 0 else 1)
        return nd

    F = together(rewrite(g, fn) / (I * z))
    if depends(F, x) or not isrational(F, z):
        return None
    n, d, lc, rts = _rational_parts(F, z)
    tot = number(0)
    for i, (r, m) in enumerate(rts):
        mod = abs(numval(r, prob.sample))
        if abs(mod - 1) < 1e-12:
            raise NotApplicable("period: a pole on the unit circle")
        if mod < 1:
            if api.free_symbols(r) & prob.params:
                prob.conditions.append(api.lt(api.modulus(r), 1))
            tot = tot + _residue(n, lc, rts, i, number(1), z)
    return 2 * pi * I * tot


def _integer_multiple(arg, x):
    k = together(diff(arg, x))
    return not depends(k, x) and intvalue(k) is not None and not depends(together(arg - k * x), x)


# ---------------------------------------------------------------------------------------------- route


def route(prob):
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    bad = [c for c in calls(f) if depends(c, x) and c.name not in _TRIG + ("exp", "log")]
    if bad:
        return None
    if isinf(a) and isinf(b):
        if str(a) == "-oo" and str(b) == "oo":
            if calls(f, ("log",)):
                return None
            return _realline(prob, f)
        return None
    if not isinf(a) and a == 0 and isinf(b) and str(b) == "oo":
        v = _binomial_moment(prob, f)
        if v is not None:
            return v
        if not calls(f, ("log",)) and _even(f, x, prob):
            v = _realline(prob, f)
            if prob.pv:
                raise NotApplicable("a principal value on the half line")
            return v / 2 if v is not None else None
        if calls(f, _TRIG + ("exp",)):
            return None
        return _halfline(prob, f)
    if isinf(a) or isinf(b) or calls(f, ("log",)):
        return None
    if not any(depends(c, x) for c in calls(f, _TRIG + ("exp",))):
        return None
    width = simp(b - a)
    if width == 2 * pi:
        return _period(prob, f, a, b)
    if width == pi and a == 0 and _even(f, x, prob):        # [0, pi], f even: half of [-pi, pi]
        v = _period(prob, f, -pi, b)
        v = v / 2 if v is not None else None
        if v is not None:
            return v
    return _finite_fourier(prob, f)


def _ei_like(z, upper: bool):
    """An antiderivative-in-z of exp(z)/z analytic along the path: Ei(z) (cut z < 0) when the path may cross the
    positive real axis, -E1(-z) (cut z > 0) when it may cross the negative one."""
    return api.expIntegralEi(z) if upper else -api.expIntegralE(1, -z)


def _exp_pole_antiderivative(k, c, m, x, sign_ci):
    """An antiderivative of exp(I k x)/(x - c)^m (k real, nonzero): m = 1 is exp(I k c) G(I k (x - c)) with G = Ei or
    -E1(-.) chosen by the sign of k Im(c) (the vertical line z = I k (x - c) meets the real axis at k Im c);
    higher orders by parts."""
    ik = I * k
    G = lambda z: _ei_like(z, sign_ci >= 0)
    cur = exp(ik * c) * G(ik * (x - c))
    for j in range(2, m + 1):
        cur = (-exp(ik * x) * (x - c) ** (1 - j) + ik * cur) / (j - 1)
    return cur


def _exp_poly_antiderivative(k, j, x):
    """An antiderivative of x^j exp(I k x)."""
    ik = I * k
    return exp(ik * x) * sum(((-1) ** l * math.factorial(j) // math.factorial(j - l) * x ** (j - l) / ik ** (l + 1)
                              for l in range(j + 1)), number(0))


def _finite_fourier(prob, f):
    """int_a^b R(x) exp(I k x) dx over a finite interval (also with cos, sin) for rational R: partial fractions,
    antiderivatives with Ei / E1 of complex arguments continuous along the path (the branch is chosen by which
    half plane the pole lies in), polynomial parts by integration by parts. Poles inside [a, b] are refused."""
    from .definite import apartfull, Refused
    x, a, b = prob.x, prob.a, prob.b
    parts = fourierParts(f, x)
    if not parts or all(k == 0 for k in parts):
        return None
    total = number(0)
    for k, R in parts.items():
        if depends(k, x):
            return None
        if k == 0:
            total = total + prob.recurse(R, x, a, b)
            continue
        sk = prob.sign(k)
        if sk == 0:
            return None
        ap = apartfull(R, x)
        if ap is None:
            return None
        poly, poles = ap
        F = number(0)
        for j, cj in poly.items():
            F = F + cj * _exp_poly_antiderivative(k, j, x)
        for c, ks in poles.items():
            cv = numval(c, prob.sample)
            ci = cv.imag
            lo, hi = numval(a, prob.sample).real, numval(b, prob.sample).real
            if abs(ci) < 1e-13 * max(1.0, abs(cv)) and lo - 1e-12 <= cv.real <= hi + 1e-12:
                raise Refused(f"the integrand has a pole at {c} inside [{a}, {b}]")
            side = 1 if sk * ci > 0 else -1
            for m, cm in ks.items():
                F = F + cm * _exp_pole_antiderivative(k, c, m, x, side)
        total = total + substitute(F, {x: b}) - substitute(F, {x: a})
    return total


def residueIntegral(f, x, a, b, assume=None):
    """The contour-integration value of int_a^b f dx (unverified; wolfsymb.integrate verifies), or None."""
    from .definite import Problem
    prob = Problem(api._as_expr(f), x, a, b, assume)
    return route(prob)


# ---------------------------------------------------------------------------------------------- Euler


def _exp_terms(f, x):
    """[(coefficient, power s, quadratic coefficient c2, linear coefficient c1)] with
    f = sum coefficient x^s exp(c2 x^2 + c1 x) (trigonometric factors as exponentials), or None."""
    from fractions import Fraction
    g = expand(trig_to_exp(f)) if calls(f, _TRIG) else expand(f)
    out = []
    for t in terms(g):
        s, arg, coef = Fraction(0), number(0), number(1)
        sym_s = number(0)
        for fac in factors(t):
            base, e = (fac.args[0], fac.args[1]) if fac.kind == "pow" else (fac, number(1))
            if base == x and not depends(e, x):
                if ratvalue(e) is not None:
                    s += ratvalue(e)
                else:
                    sym_s = sym_s + e
            elif base.kind == "call" and base.name == "exp" and depends(base, x):
                arg = arg + base.args[0] * e
            elif not depends(fac, x):
                coef = coef * fac
            else:
                return None
        cs = pcoeffs(arg, x) if depends(arg, x) else {}
        if any(k > 2 or k < 0 for k in cs):
            return None
        c0 = together(arg - cs.get(1, 0) * x - cs.get(2, 0) * x ** 2)
        if depends(c0, x):
            return None
        out.append((coef * exp(c0) if c0 != 0 else coef, rational(s.numerator, s.denominator) + sym_s,
                    cs.get(2, number(0)), cs.get(1, number(0))))
    return out


def eulerroute(prob):
    """x^s exp(-c x) and x^s exp(-c x^2) over (0, oo) (Gamma function), polynomials times exp(quadratic)
    over the real line (shift of the contour to the saddle)."""
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    if any(depends(c, x) and c.name not in ("exp",) + _TRIG for c in calls(f)):
        return None
    if not calls(f, ("exp",)) and not calls(f, ("cosh", "sinh")):
        return None
    ts = _exp_terms(f, x)
    if not ts:
        return None
    full = isinf(a) and isinf(b) and str(a) == "-oo" and str(b) == "oo"
    half = not isinf(a) and a == 0 and isinf(b) and str(b) == "oo"
    if not (full or half):
        return None
    if half:
        _euler_divergence(prob, ts)
    total = number(0)
    for coef, s, c2, c1 in ts:
        if full:
            k = intvalue(s)
            if k is None or k < 0 or c2 == 0:
                return None
            c = -c2
            if prob.sign(api.re(c)) <= 0:
                return None
            shift = c1 / (2 * c)                       # x = y + shift
            pre = coef * exp(c1 ** 2 / (4 * c))
            poly = pcoeffs(expand((api.symbol("eulery") + shift) ** k), api.symbol("eulery"))
            acc = number(0)
            for j, cj in poly.items():
                if j % 2 == 0:
                    m = j // 2
                    dfact = 1
                    for q in range(1, 2 * m, 2):
                        dfact *= q
                    acc = acc + cj * dfact * api.sqrt(pi) / (2 ** m * c ** (m + rational(1, 2)))
            total = total + pre * acc
        else:
            if c2 != 0 and c1 != 0:
                return None
            if c2 != 0:
                c = -c2
                if prob.sign(api.re(c)) <= 0:
                    return None
                total = total + coef * _gamma((s + 1) / 2) / (2 * c ** ((s + 1) / 2))
            else:
                c = -c1
                if c == 0 or prob.sign(api.re(c)) <= 0:
                    return None
                total = total + coef * _gamma(s + 1) / c ** (s + 1)
    return total


def _euler_divergence(prob, ts):
    """Raise Divergent when sum coef x^s exp(-c2 x^2 - c1 x) over (0, oo) diverges at 0 (the terms with the
    smallest Re s <= -1 do not cancel there) or at oo (a term without decay that does not cancel)."""
    from .definite import Divergent
    vals = []
    for coef, sv, c2, c1 in ts:
        try:
            se = complex(numval(sv, prob.sample)).real
            cv = complex(numval(coef, prob.sample))
        except Exception:  # noqa: BLE001
            return
        vals.append((se, cv, sv))
    if not vals:
        return
    smin = min(v[0] for v in vals)
    if smin <= -1 + 1e-12:
        lead = sum(cv for se, cv, _ in vals if abs(se - smin) < 1e-12)
        if abs(lead) > 1e-12:
            sv = next(sv for se, _, sv in vals if abs(se - smin) < 1e-12)
            raise Divergent(f"the integral diverges at 0: the integrand behaves like x^({sv}) with Re <= -1 there "
                            f"(Gamma({api.expand(sv + 1)}) is infinite)")
    for coef, sv, c2, c1 in ts:
        try:
            d2 = complex(numval(c2, prob.sample)).real if c2 != 0 else 0.0
            d1 = complex(numval(c1, prob.sample)).real if c1 != 0 else 0.0
        except Exception:  # noqa: BLE001
            return
        if d2 > 1e-12 or (d2 == 0 and d1 > 1e-12):
            if len(ts) == 1:
                raise Divergent("the integral diverges at oo: the exponential factor grows")


def _gamma(z):
    """Gamma(z), with half-integers as rational multiples of sqrt(pi) and positive integers as factorials."""
    q = ratvalue(z)
    if q is not None and q.denominator == 1 and q > 0:
        return number(math.factorial(int(q) - 1))
    if q is not None and q.denominator == 2:
        n = int(q - Fraction(1, 2))
        if n >= 0:
            return rational(math.factorial(2 * n), 4 ** n * math.factorial(n)) * api.sqrt(pi)
        m = -n
        return rational((-4) ** m * math.factorial(m), math.factorial(2 * m)) * api.sqrt(pi)
    return api.gamma(z)
