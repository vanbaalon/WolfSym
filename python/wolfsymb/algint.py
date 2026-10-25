"""Indefinite integrals of algebraic functions R(x, sqrt(P)) (integration plan P5).

The integrand is split additively by its radicand (the product of the factors with odd multiplicity under
square roots); each part R(x)/sqrt(s) is integrated by the degree h of s:
  h = 0  rational (partial fractions, calculus._int_rational);
  h = 1  u = sqrt(a + b x) makes it rational;
  h = 2  the reduction of wolfsymb.elliptic (over Q(parameters), no radicals) to d(G sqrt(s)) + alpha/sqrt(s)
         + sum A_j/q_j/sqrt(s), with the elementary basic integrals (log or asin; u = 1/(x - c) at the poles);
  h = 3, 4  G sqrt(s) plus the definite elliptic integral from a base point (a root next to the region, else a
         regular point) to x (wolfsymb.elliptic.definite).
Square roots are oriented on the region of the sample point (parameter values and a value of x): the
antiderivative holds on the interval of x around the sample where the factors keep their signs, and it is
checked there against the numerical integral.
"""

from __future__ import annotations

from . import api
from . import elliptic as E
from .elliptic import _NotElliptic, _value

__all__ = ["integrate_algebraic"]


def integrate_algebraic(f, x, sample):
    """An antiderivative of f (a sum of R(x) prod sqrt(P_j)^(+-1) terms) valid around the sample point
    (a dict with a value for x and the parameters); None when f is not of this kind."""
    with E.region({x}):
        F = _integrate_algebraic(api._as_expr(f), x, sample)
        if F is None:
            return None
        F = _drop_constants(F, x)
        try:
            C = _drop_constants(E.compact(F, sample), x)
            if api.leaf_count(C) < api.leaf_count(F) and E._evaluable(C, sample):
                F = C
        except Exception:  # noqa: BLE001
            pass
    return F


def _integrate_algebraic(f, x, sample):
    groups = _by_radicand(f, x, sample)
    if groups is None:
        return None
    total = api._as_expr(0)
    for key, part in groups.items():
        try:
            F = _integrate_part(part, x, sample)
        except _NotElliptic:
            return None
        if F is None:
            return None
        total = total + F
    return total


def _by_radicand(f, x, sample):
    """{radicand signature: sum of terms}: the terms of f grouped by the squarefree part of what is under their
    square roots (None when a term is not algebraic of this kind)."""
    groups = {}
    terms = api.expand(f) if f.kind == "add" else f
    if terms.kind != "add" and any(g.kind == "add" and any(n.kind == "pow" and E._half_integer(n.args[1])
                                                            for n in E._pows(g))
                                   for g in (f.args if f.kind == "mul" else [])):
        terms = api.expand(f)                         # a sum with radicals inside a product: distribute
    for t in (terms.args if terms.kind == "add" else [terms]):
        try:
            R, bases = E._split(t, x)
            sig = _signature(bases, x)
        except _NotElliptic:
            if E._rational_in(t, x):
                sig = ()
            else:
                return None
        groups[sig] = groups.get(sig, api._as_expr(0)) + t
    return groups


def _signature(bases, x):
    odd = {}
    for b in bases:
        t = api.factor(api.together(b))
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
                g, m = g.args[0], int(g.args[1].to_python())
            if x not in api.free_symbols(g):
                continue
            g = _monic(g, x)
            odd[str(g)] = odd.get(str(g), 0) + m
    return tuple(sorted(k for k, m in odd.items() if m % 2))


def _monic(g, x):
    co = api.coefficients(api.expand(g), x)
    return api.expand(g / co[max(co)])


def _integrate_part(f, x, sample):
    from .calculus import _int_rational
    if E._rational_in(f, x):
        return _int_rational(api.together(f), x)
    R, s, const, factors, quads = _normalize(f, x, sample)
    h = api.degree(s, x)
    if h == 1:
        (a, b), = factors                              # s = a + b x, u = sqrt(s), x = (u^2 - a)/b
        u = api.symbol("wsAlgU")
        g = api.together(api.substitute(R, {x: (u ** 2 - a) / b}) * 2 / b)
        G = _int_rational(g, u)
        return None if G is None else const * api.substitute(G, {u: api.sqrt(a + b * x)})
    if h == 2:
        return const * _quadratic(R, s, x, sample)
    if h in (3, 4):
        if _odd(f, x):                               # x R(x^2)/sqrt(S(x^2)): u = x^2 halves the degree
            G = _odd_reduce(f, x, sample)
            if G is not None:
                return G
        return _elliptic(f, x, sample, factors)
    raise _NotElliptic()


def _normalize(f, x, sample):
    """f = const * R(x) / sqrt(s) with s the product of the oriented factors (a polynomial without radicals)."""
    R, bases = E._split(f, x)
    xs = sample[x]
    const = api._as_expr(1)
    factors, quads, s = [], [], api._as_expr(1)
    for base in bases:
        k = api._as_expr(1)
        t = api.factor(api.together(base))
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
                g, m = g.args[0], int(g.args[1].to_python())
            if x not in api.free_symbols(g):
                k = k * g ** m
                continue
            lin, lead = E._split_factor(g, x, sample, xs, quads if m % 2 else None)
            sigma = 1
            for a, b, flip in lin:
                sigma = -sigma if flip else sigma
                if abs(_value(a, sample).imag) < 1e-30 and abs(_value(b, sample).imag) < 1e-30:
                    E._register(a + b * x)
                if m % 2:
                    factors.append((a, b))
            L = api.cancel(g / (lead * sigma))
            k = k * (lead * sigma) ** m
            R = R * L ** ((1 - m) // 2 if m % 2 else -m // 2)
            if m % 2:
                s = s * L
        kv = _value(k, sample)
        const = const / (api.sqrt(k) if kv.real > 0 else api.I * api.sqrt(-k))
    return api.together(R), api.expand(s), const, factors, quads


# ---------------------------------------------------------------- h = 2: elementary

def _quadratic(R, s, x, sample):
    B, G = E._reduce(R, s, x, 2)
    total = api._as_expr(0)
    for kind, coef in B.items():
        if kind == "one":
            total = total + coef * _inv_sqrt(s, x, x, sample)
        elif kind == "x":
            # h = 2: the basis has degree <= 0; x / sqrt(s) is d sqrt(s) / A minus a constant multiple
            co = api.coefficients(s, x)
            A, Bc = co[2], co.get(1, api._as_expr(0))
            total = total + coef * (api.sqrt(s) / A - Bc / (2 * A) * _inv_sqrt(s, x, x, sample))
        elif kind == "x2":
            raise _NotElliptic()
        else:
            q, A = kind[1], coef
            for c, beta in E._partial_roots(A, q, x, sample):
                total = total + beta * _third_quadratic(s, x, c, sample)
    return total + G * api.sqrt(s)


def _inv_sqrt(s, t, x, sample, root=None):
    """int dt / sqrt(s(t)), s = A t^2 + B t + C, as a function of t, oriented at the sample (x = sample value
    of the variable that t stands for); root: the expression to write for sqrt(s(t))."""
    co = api.coefficients(api.expand(s), t)
    zero = api._as_expr(0)
    A, B, C = co.get(2, zero), co.get(1, zero), co.get(0, zero)
    rs = api.sqrt(s) if root is None else root
    if A == 0:                                       # a linear radicand: 2 sqrt(s) / B
        return 2 * rs / B
    av = _value(A, sample)
    if av.real > 0:
        sa = E._psqrt(A, sample)
        arg = 2 * sa * rs + 2 * A * t + B
        if _value(arg, sample).real > 0:
            return api.log(arg) / sa
        return -api.log(2 * sa * rs - 2 * A * t - B) / sa
    D = B ** 2 - 4 * A * C
    return -api.asin((2 * A * t + B) / E._psqrt(D, sample)) / api.sqrt(-A)


def _third_quadratic(s, x, c, sample):
    """int dx / ((x - c) sqrt(s)), s(c) != 0: u = 1/(x - c), sqrt(s) = sig (x - c) sqrt(q(u)) with
    q(u) = s(c) u^2 + s'(c) u + A, the sign sig chosen at the sample; = -sig int du / sqrt(q(u))."""
    u = api.symbol("wsAlgV")
    co = api.coefficients(api.expand(s), x)
    A = co[2]
    s0 = api.substitute(s, {x: c})
    s1 = api.substitute(api.diff(s, x), {x: c})
    q = s0 * u ** 2 + s1 * u + A
    U = 1 / (x - c)
    lhs = _value(api.sqrt(s), sample)
    rhs = _value((x - c) * api.sqrt(api.substitute(q, {u: U})), sample)
    sig = 1 if abs(lhs - rhs) < 1e-12 * max(1, abs(lhs)) else -1
    uv = dict(sample)
    uv[u] = api.substitute(U, sample)
    J = _inv_sqrt(q, u, u, uv, root=sig * api.sqrt(s) * u)    # sqrt(q(u)) = sig sqrt(s) / (x - c)
    return -sig * api.together(api.substitute(J, {u: U})) if False else -sig * api.substitute(J, {u: U})


# ---------------------------------------------------------------- h = 3, 4: elliptic

def _elliptic(f, x, sample, factors):
    """const (G sqrt(s) + int_{r}^{x} B(t)/sqrt(s(t)) dt): the algebraic part from the reduction, the basis part
    (1, x, x^2 and A_j/q_j, without poles at the roots of s) as a definite integral from the nearest root r of
    s. Carlson's formulas hold for x on one side of the base point; a root is a boundary of the region, so the
    antiderivative holds on all of it."""
    R, s, const, factors, quads = _normalize(f, x, sample)
    h = api.degree(s, x)
    B, G = E._reduce(R, s, x, h)
    t = api.symbol("wsAlgT")
    Bt = api._as_expr(0)
    for kind, coef in B.items():
        if kind == "one":
            Bt = Bt + coef
        elif kind == "x":
            Bt = Bt + coef * t
        elif kind == "x2":
            Bt = Bt + coef * t ** 2
        else:
            Bt = Bt + api.substitute(coef / kind[1], {x: t})
    alg = const * G * api.sqrt(s)
    if Bt == 0:
        return alg
    st = api.substitute(s, {x: t})
    if E._even(st, t) and not E._even(Bt, t):
        # s even: the odd part of the basis is elementary (u = t^2 halves the degree), the even part elliptic
        Bm = api.substitute(Bt, {t: -t})
        odd, even = api.together((Bt - Bm) / 2), api.together((Bt + Bm) / 2)
        Fo = _odd_reduce(api.substitute(odd, {t: x}) / api.sqrt(s), x, sample)
        if Fo is not None:
            if even == 0:
                return alg + const * Fo
            Bt = even
            alg = alg + const * Fo
    g = api.together(Bt) / api.sqrt(st)
    xs = sample[x]
    xv = _value(xs, sample).real
    # real roots of s and real poles of the basis part (the third-kind poles)
    points = []
    for a, b in factors:
        if abs(_value(a, sample).imag) < 1e-30 and abs(_value(b, sample).imag) < 1e-30 and _value(b, sample) != 0:
            r = api.cancel(-a / b)
            points.append((_value(r, sample).real, r, True))
    den = api.denominator(api.together(Bt))
    if t in api.free_symbols(den):
        fd = api.factor(den)
        for hq in (fd.args if fd.kind == "mul" else [fd]):
            if hq.kind == "pow" and hq.args[1].is_number():
                hq = hq.args[0]
            if t not in api.free_symbols(hq) or api.degree(api.expand(hq), t) > 2:
                continue
            for c, _ in E._partial_roots(api._as_expr(1), hq, t, {**sample, t: xs}):
                cv = _value(c, sample)
                if abs(cv.imag) < 1e-30:
                    points.append((cv.real, c, False))
    smp = {k: v for k, v in sample.items() if k != x}
    smp[x] = xs
    best = None
    for side in (-1, 1):
        near = [p for p in points if side * (p[0] - xv) > 1e-12]
        if not near:
            continue
        pv, r0, ok = min(near, key=lambda p: abs(p[0] - xv))
        if not ok:
            continue
        lo, hi, sgn = (r0, x, 1) if side < 0 else (x, r0, -1)
        try:
            v = E.definite(g, t, lo, hi, smp)
        except Exception:  # noqa: BLE001 - the other side
            v = None
        if v is not None and (best is None or api.leaf_count(v) < api.leaf_count(best)):
            best = sgn * v
    if E._even(g, t):                                   # base 0: the even route gives an odd function of x,
        try:                                            # valid on both sides of 0 (F(asin x | m), E(asin x | m))
            between = [p for p in points if min(0, xv) - 1e-12 <= p[0] <= max(0, xv) + 1e-12]
            if not between and abs(_value(api.substitute(g, {t: 0}), sample)) < float("inf"):
                if _value(xs, sample).real > 0:
                    v = E.definite(g, t, api._as_expr(0), x, smp)
                else:
                    v = E.definite(g, t, x, api._as_expr(0), smp)
                    v = None if v is None else -v
                if v is not None and (best is None or api.leaf_count(v) < api.leaf_count(best)):
                    best = v
        except Exception:  # noqa: BLE001
            pass
    if best is None and not points:
        # no real root (complex roots only): from a rational point below the sample; valid above it
        import math
        x0 = api.rational(math.floor(xv * 64) - 1, 64)
        best = E.definite(g, t, x0, x, smp, signed=True)       # two-sided Carlson forms
    if best is None:
        return None
    return alg + const * best


def _odd_reduce(f, x, sample):
    """f odd in x with an even radicand: int f dx = int f(sqrt(u))/(2 sqrt(u)) du at u = x^2 (half the degree),
    or None."""
    u = api.symbol("wsAlgW")
    g = api.substitute(f / x, {x: api.sqrt(u)}) / 2
    smp = dict(sample)
    smp[u] = sample[x] ** 2
    try:
        G = integrate_algebraic(g, u, smp)
    except _NotElliptic:
        return None
    return None if G is None else api.substitute(G, {u: x ** 2})


def _odd(f, x):
    try:
        return api.together(api.substitute(f, {x: -x}) + f) == 0
    except Exception:  # noqa: BLE001
        return False


def _drop_constants(F, x):
    """An antiderivative without its additive terms free of x."""
    F = api.expand(F) if F.kind == "add" else F
    if F.kind != "add":
        return F
    return sum((t for t in F.args if x in api.free_symbols(t)), api._as_expr(0))


# ---------------------------------------------------------------- trigonometric integrands (G&R 2.58-2.62)

_TRIG = ("sin", "cos", "tan", "cot", "sec", "csc")


def _trig_argument(f, x):
    """The common argument c x of the trigonometric functions in f (after expanding multiples), or None."""
    arg = None
    for n in E._calls(f):
        if n.name in _TRIG and x in api.free_symbols(n):
            a = n.args[0]
            if api.expand(a - api.coefficients(api.expand(a), x).get(1, api._as_expr(0)) * x) != 0:
                return None                            # not a multiple of x
            if arg is None:
                arg = a
            elif api.expand(a - arg) != 0:
                return None
        elif n.kind == "call" and x in api.free_symbols(n) and n.name not in _TRIG:
            return None
    return arg


def integrate_trig(f, x, sample, interval=None):
    """An antiderivative of an algebraic function of sin, cos (tan, cot, sec, csc) of c x, by t = sin(c x),
    cos(c x), tan(c x) or tan(c x / 2), valid on the interval around sample[x] where the substitution is
    monotone (|c x| < pi/2 for sin and tan, 0 < c x < pi for cos, |c x| < pi for tan(c x / 2), shifted by
    periods); interval (lo, hi): only substitutions valid on all of it. None when no substitution gives an
    algebraic integral we can do."""
    from .trig import trig_expand
    f = api._as_expr(f)
    arg = _trig_argument(f, x)
    if arg is None:
        g = trig_expand(f)
        arg = _trig_argument(g, x)
        if arg is None:
            return None
        f = g
    c = api.coefficients(api.expand(arg), x)[1]
    t = api.symbol("wsTrigT")
    xs = sample[x]
    sv = _value(api.sin(arg), sample).real
    cv = _value(api.cos(arg), sample).real
    radical = any(n.kind == "pow" and E._half_integer(n.args[1]) for n in E._pows(f))
    subs = ["sin", "cos", "tan", "tan2"] if radical else ["tan2", "sin", "cos", "tan"]
    mixed = False                                   # a radicand with both sin and cos to odd powers: tan(x/2)
    for n in E._pows(f):
        if n.kind == "pow" and E._half_integer(n.args[1]):
            names = {m.name for m in E._calls(n.args[0]) if m.name in ("sin", "cos")}
            if names == {"sin", "cos"}:
                try:
                    bm = api.substitute(n.args[0], {x: -x})
                    mixed = api.together(bm - n.args[0]) != 0 and api.together(
                        api.substitute(n.args[0], {x: api.pi - x}) - n.args[0]) != 0
                except Exception:  # noqa: BLE001
                    mixed = True
    if mixed:                                       # a + b sin + c cos = a + R sin(y), y = arg + delta (G&R 2.617)
        try:
            F = _phase_shift(f, x, arg, c, sample)
            if F is not None:
                return F
        except Exception:  # noqa: BLE001
            pass
    if mixed:                                       # the widest interval of validity: (-pi, pi) in c x
        try:
            F = _trig_substitute(f, x, arg, c, t, "tan2", sample, sv, cv)
            if F is not None:
                return F
        except Exception:  # noqa: BLE001
            pass
    best = None
    import math
    av = _value(arg, sample).real
    for kind in subs:
        if interval is not None:                      # the window of monotonicity around the sample
            half = math.pi if kind == "tan2" else math.pi / 2
            off = math.pi / 2 if kind == "cos" else 0.0
            per = 2 * half
            k = math.floor((av - off + half) / per)
            wlo, whi = off - half + k * per, off + half + k * per
            cc = _value(c, sample).real                 # (not cv: that is cos(arg) at the sample)
            lo, hi = (_value(e, sample).real * cc for e in interval)
            lo, hi = min(lo, hi), max(lo, hi)
            if lo < wlo - 1e-12 or hi > whi + 1e-12:
                continue
        try:
            F = _trig_substitute(f, x, arg, c, t, kind, sample, sv, cv)
        except _NotElliptic:
            F = None
        except Exception:  # noqa: BLE001 - another substitution
            F = None
        if F is not None and (best is None or api.leaf_count(F) < api.leaf_count(best)):
            best = F
            if api.leaf_count(best) <= 80:              # compact enough: skip the remaining substitutions
                break
    return best


def _trig_substitute(f, x, arg, c, t, kind, sample, sv, cv):
    one = api._as_expr(1)
    S, C, dx = None, None, None
    sq = api.sqrt(1 - t ** 2)
    if kind == "sin":                                   # cos = sig sqrt(1 - t^2), dx = dt / (c cos)
        sig = 1 if cv > 0 else -1
        S, C = t, sig * sq
        dx = 1 / (c * C)
        tv = api.sin(arg)
    elif kind == "cos":                                 # sin = sig sqrt(1 - t^2), dx = -dt / (c sin)
        sig = 1 if sv > 0 else -1
        S, C = sig * sq, t
        dx = -1 / (c * S)
        tv = api.cos(arg)
    elif kind == "tan":                                 # cos = sig / sqrt(1 + t^2), sin = t cos
        sig = 1 if cv > 0 else -1
        C = sig / api.sqrt(1 + t ** 2)
        S = t * C
        dx = 1 / (c * (1 + t ** 2))
        tv = api.tan(arg)
    else:                                               # Weierstrass: no square roots appear
        S, C = 2 * t / (1 + t ** 2), (1 - t ** 2) / (1 + t ** 2)
        dx = 2 / (c * (1 + t ** 2))
        tv = api.tan(arg / 2)
    rep = {"sin": S, "cos": C, "tan": S / C, "cot": C / S, "sec": 1 / C, "csc": 1 / S}

    def visit(n, new):
        if n.kind == "call" and n.name in rep and api.expand(n.args[0] - arg) == 0:
            return rep[n.name]
        return api.rebuild(n, new) if new else n
    from .calculus import _walk
    g = _walk(f, visit, {}) * dx
    smp = dict(sample)
    smp[t] = tv if not sample else api.substitute(tv, sample)
    G = integrate_algebraic(g, t, smp)
    if G is None:
        return None
    return _back(G, t, tv, kind, arg, sample)


def _back(G, t, tv, kind, arg, sample):
    """t -> tv in G, with sqrt(1 - t^2) -> |cos| or |sin| and asin(sin(arg)) -> arg (atan(tan(arg)) -> arg) on the
    branch of the sample."""
    from .calculus import _walk
    smp = dict(sample)
    smp[t] = api.substitute(tv, sample) if sample else tv
    fixed = [1 - t, 1 + t] if kind in ("sin", "cos") else [1 + t ** 2]
    with E.region({t}, fixed):
        return _back_in(G, t, tv, kind, arg, sample, smp)


def _back_in(G, t, tv, kind, arg, sample, smp):
    from .calculus import _walk
    G = E._split_radicals(G, smp)
    if kind in ("sin", "cos"):
        other = api.cos(arg) if kind == "sin" else api.sin(arg)
        osg = 1 if _value(other, sample).real > 0 else -1
    elif kind == "tan":
        csg = 1 if _value(api.cos(arg), sample).real > 0 else -1

    G = E._merge_radicals(G, smp)

    def regroup(n, new):    # sqrt(P(t)): (1 - t)(1 + t) -> 1 - t^2, the rest expanded when even in t
        n = api.rebuild(n, new) if new else n
        if not (n.kind == "pow" and E._half_integer(n.args[1]) and t in api.free_symbols(n.args[0])):
            return n
        base, q = n.args
        fac = api.factor(api.together(base))
        num, den = api.numerator(fac), api.denominator(fac)
        def split(poly):
            m1 = m2 = 0
            rest = api._as_expr(1)
            for g in (poly.args if poly.kind == "mul" else [poly]):
                e = 1
                if g.kind == "pow" and g.args[1].is_number():
                    g, e = g.args[0], int(g.args[1].to_python())
                if api.expand(g - (1 - t)) == 0 or api.expand(g - (t - 1)) == 0:
                    m1 += e
                    rest = rest * (g / (1 - t)) ** e      # a sign -1 for t - 1
                elif api.expand(g - (1 + t)) == 0:
                    m2 += e
                else:
                    rest = rest * g ** e
            j = min(m1, m2)
            rest = rest * (1 - t) ** (m1 - j) * (1 + t) ** (m2 - j)
            ex = api.expand(rest)
            try:
                even = all(k % 2 == 0 for k in api.coefficients(ex, t))
            except Exception:  # noqa: BLE001
                even = False
            return j, (ex if even else rest)
        jn, rn = split(num)
        jd, rd = split(den)
        j = jn - jd
        rest = rn / rd
        if j == 0 or not E._positive(rest, smp):
            return n
        return (1 - t ** 2) ** (j * q) * rest ** q
    if kind in ("sin", "cos"):
        G = _walk(G, regroup, {})

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "pow" and E._half_integer(n.args[1]) and t in api.free_symbols(n.args[0]):
            base, q = n.args
            if kind in ("sin", "cos"):
                r = api.cancel(base / (1 - t ** 2))
                if t not in api.free_symbols(r):               # (r (1 - t^2))^q = r^q |other|^(2q)
                    return r ** q * (osg * other) ** (2 * q)
                if api.expand(base - (1 - t ** 2)) == 0:
                    return (osg * other) ** (2 * q)
            if kind == "tan":
                r = api.cancel(base / (1 + t ** 2))
                if t not in api.free_symbols(r):
                    return r ** q * (csg / api.cos(arg)) ** (2 * q)
        return n
    G = _walk(G, visit, {})
    G = api.substitute(G, {t: tv})

    def sincos(e):          # tan, cot, sec, csc of arg through sin and cos (cos(x) tan(x) -> sin(x))
        def v(m, new):
            m = api.rebuild(m, new) if new else m
            if m.kind == "call" and m.name in ("tan", "cot", "sec", "csc") and api.expand(m.args[0] - arg) == 0:
                S, C = api.sin(arg), api.cos(arg)
                return {"tan": S / C, "cot": C / S, "sec": 1 / C, "csc": 1 / S}[m.name]
            return m
        return api.cancel(_walk(e, v, {}))

    def inverse(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("asin", "atan", "acos") and n.args[0].kind != "call":
            inner = sincos(n.args[0])
            if inner.kind == "call":
                n = api.rebuild(n, [inner])
        if n.kind == "call" and n.name in ("asin", "atan", "acos") and n.args[0].kind == "call":
            inner = n.args[0]
            if (n.name, inner.name) in (("asin", "sin"), ("atan", "tan"), ("acos", "cos")) and api.expand(inner.args[0] - arg) == 0:
                av = _value(arg, sample).real
                import math
                lo, hi = ((-math.pi / 2, math.pi / 2) if n.name != "acos" else (0, math.pi))
                k = math.floor((av - lo) / math.pi)
                if lo + k * math.pi < av < hi + k * math.pi and (k == 0 or n.name == "atan"):
                    return arg - k * api.pi
        return n
    G = _walk(G, inverse, {})
    return _tidy(G, sample)


def _tidy(G, sample):
    """Square roots of positive quantities merged per product and their radicands expanded:
    sqrt(1 - k sin x) sqrt(1 + k sin x) -> sqrt(1 - k^2 sin(x)^2)."""
    from .calculus import _walk
    G = E._merge_radicals(G, sample)

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "pow" and E._half_integer(n.args[1]) and api.free_symbols(n.args[0]):
            b = api.together(api.expand(n.args[0]))
            if api.leaf_count(b) <= api.leaf_count(n.args[0]) and E._positive(b, sample):
                return b ** n.args[1]
        return n
    try:
        return _walk(G, visit, {})
    except Exception:  # noqa: BLE001
        return G


def _phase_shift(f, x, arg, c, sample):
    """A radicand a + b sin(arg) + c cos(arg): with R = sqrt(b^2 + c^2), y = arg + delta, cos delta = b/R,
    sin delta = c/R, it is a + R sin y, and sin(arg) = (b sin y - c cos y)/R, cos(arg) = (b cos y + c sin y)/R;
    the integral in y (t = sin y gives real roots), mapped back with sin y = (b sin + c cos)/R,
    cos y = (b cos - c sin)/R, y = arg + 2 atan(c/(R + b))."""
    from .calculus import _walk
    S, Cs = api.symbol("wsPhS"), api.symbol("wsPhC")
    rad = [n for n in E._pows(f) if n.kind == "pow" and E._half_integer(n.args[1])
           and {m.name for m in E._calls(n.args[0]) if m.name in ("sin", "cos")} == {"sin", "cos"}]
    if not rad:
        return None
    base = rad[0].args[0]

    def to_sc(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("sin", "cos") and api.expand(n.args[0] - arg) == 0:
            return S if n.name == "sin" else Cs
        return n
    B = api.expand(_walk(base, to_sc, {}))
    try:
        co = api.coefficients(B, [S, Cs])
    except Exception:  # noqa: BLE001
        return None
    if set(co) - {(0, 0), (1, 0), (0, 1)}:
        return None
    zero = api._as_expr(0)
    bb, cc = co.get((1, 0), zero), co.get((0, 1), zero)
    R = E._psqrt(bb ** 2 + cc ** 2, sample)
    y = api.symbol("wsPhY")
    delta = 2 * api.atan(cc / (R + bb))
    rep = {"sin": (bb * api.sin(y) - cc * api.cos(y)) / R, "cos": (bb * api.cos(y) + cc * api.sin(y)) / R}

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("sin", "cos", "tan", "cot", "sec", "csc") and api.expand(n.args[0] - arg) == 0:
            sn, cn = rep["sin"], rep["cos"]
            return {"sin": sn, "cos": cn, "tan": sn / cn, "cot": cn / sn, "sec": 1 / cn, "csc": 1 / sn}[n.name]
        if n.kind == "pow" and E._half_integer(n.args[1]):    # a + R sin y: the cos y terms cancel
            return api.together(api.expand(n.args[0])) ** n.args[1]
        return n
    g = _walk(f, visit, {}) / c                     # dx = dy / c
    if any(n.kind == "pow" and E._half_integer(n.args[1]) and
           {m.name for m in E._calls(n.args[0]) if m.name in ("sin", "cos")} == {"sin", "cos"} for n in E._pows(g)):
        return None                                 # still mixed: not of this form
    smp = dict(sample)
    smp[y] = api.substitute(arg + delta, sample)
    G = integrate_trig(g, y, smp)
    if G is None:
        return None

    def back(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("sin", "cos") and api.expand(n.args[0] - y) == 0:
            sx, cx = api.sin(arg), api.cos(arg)
            return (bb * sx + cc * cx) / R if n.name == "sin" else (bb * cx - cc * sx) / R
        return n
    G = _walk(G, back, {})
    return api.substitute(G, {y: arg + delta})
