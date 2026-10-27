"""Limits of functions of several variables (core plan, track C6b).

``limit_multivariate(f, [(x, a), (y, b), ...])`` decides lim f as (x, y, ...) -> (a, b, ...) (finite points or
+-oo) for quotients of analytic functions, and in particular rational functions:

* Refutation by paths. The restriction of f to lines through the point, parabolas y - b = m (x - a)^k and
  x - a = m (y - b)^k, and the curves y = c x^(beta/alpha) read off the roots of the edge forms of the Newton
  polygon of the denominator is a one-variable limit (``api.limit``, Gruntz fallback included). Two paths with
  different limits (a finite value and another one, or a finite one and infinity) refute the existence of the
  limit; both paths are returned as witnesses. So are the two iterated limits when both exist and differ.
* Proof by weighted homogeneous bounds. Write f = N / D (together + Taylor polynomials for analytic parts). For
  positive integer weights (alpha, beta) taken from the edges of the Newton polygon of D (and (1, 1)), let
  D_w be the part of D of lowest weighted degree d. When D_w is definite (no real zero besides the origin,
  decided by exact real root isolation of D_w(+-1, y) and D_w(0, +-1)), |D| >= c rho^d with
  rho = max(|x|^(1/alpha), |y|^(1/beta)), and every monomial of weighted degree k is <= rho^k, so
  N / D -> 0 if the lowest weighted degree n of N exceeds d, N / D -> +-oo if n < d and N_w is definite, and if
  n = d with N_w = c D_w the difference (N - c D) / D tends to 0, so the limit is c.
  This is the quasi-homogeneous (Newton polygon) form of the polar-coordinate bound used in the
  real-analytic bivariate case; for more than two variables only the weights (1, ..., 1) and positive
  diagonal forms are tested.

References: J. Cadavid, S. Molina, J. Velez, "Limits of quotients of bivariate real analytic functions",
J. Symbolic Comput. 50 (2013) (Newton polygon / weighted blow-up viewpoint); P. Alvandi, M. Kazemi,
M. Moreno Maza, "Computing limits of real multivariate rational functions", ISSAC 2016 (the problem as
critical-point analysis on spheres; here the one-variable path families and the definiteness test replace the
regular chain computations, so the procedure is sound but not complete: undecided cases return Unknown).
"""
from __future__ import annotations

from fractions import Fraction
from math import gcd

from . import api as _api
from .errors import UnsupportedDomainError

MULTILIMIT_CREDITS = [
    "Cadavid, Molina, Velez: Limits of quotients of bivariate real analytic functions (J. Symbolic Comput. 50, 2013)",
    "Alvandi, Kazemi, Moreno Maza: Computing limits of real multivariate rational functions (ISSAC 2016)",
]

_LINE_SLOPES = [0, 1, -1, 2, Fraction(1, 2), -2, Fraction(-1, 2), 3, -3, Fraction(1, 3)]
_POWERS = [2, 3]


class _Witness:
    __slots__ = ("path", "limit")

    def __init__(self, path, limit):
        self.path, self.limit = path, limit

    def as_dict(self):
        return {"path": self.path, "limit": self.limit}

    def __repr__(self):
        return f"{self.path}: {self.limit}"


def _is_inf(v):
    return v is _api.oo or v is _api._minus_oo or v is _api.zoo or isinstance(v, _api.DirectedInfinity)


def _decided(v):
    return v is not _api.Unknown and v is not _api.Indeterminate


def _frac_expr(m, ctx):
    m = Fraction(m)
    return _api.rational(m.numerator, m.denominator, ctx) if hasattr(_api, "rational") else _api.number(m)


def _q(m):
    m = Fraction(m)
    return _api.rational(m.numerator, m.denominator)


def _same(a, b):
    if _is_inf(a) or _is_inf(b):
        return a is b or (_is_inf(a) and _is_inf(b) and a == b)
    return _api.equivalent(a, b) is True


# ---------------------------------------------------------------------------------------- reduction


def _shift_to_origin(f, pairs):
    """f(x, y, ...) near the point -> g(u, v, ...) near 0+-: x = a + u, or x = 1/u at infinity (u -> 0).
    Returns (g, [u...], signs) where signs are None; the new variables are the old symbols."""
    ctx = pairs[0][0].context
    sub = {}
    for x, a in pairs:
        if a is _api.oo:
            sub[x] = 1 / x
        elif a is _api._minus_oo:
            sub[x] = -1 / x
        else:
            av = _api._as_expr(a, ctx)
            sub[x] = x + av if av != 0 else x
    g = _api.substitute(f, sub)
    return g, [x for x, _ in pairs]


# ---------------------------------------------------------------------------------- weighted forms


def _poly_terms(e, vars_):
    """{exponent tuple: Fraction coefficient} of a polynomial with rational coefficients, else None."""
    try:
        d = _api.coefficients(_api.expand(e), list(vars_))
    except UnsupportedDomainError:
        return None
    out = {}
    for k, c in d.items():
        if any(i < 0 for i in k):
            return None
        if c.kind != "number":
            return None
        try:
            out[tuple(k)] = Fraction(c.to_python())
        except Exception:
            return None
    return out


def _wdeg(k, w):
    return sum(i * a for i, a in zip(k, w))


def _lowest(terms, w):
    """(d, {k: c} of weighted degree d) of the lowest weighted part."""
    d = min(_wdeg(k, w) for k in terms)
    return d, {k: c for k, c in terms.items() if _wdeg(k, w) == d}


def _univariate_positive(coeffs):
    """Sign (+1/-1) when the polynomial with ascending rational coefficients has no real root, else 0."""
    c = list(coeffs)
    while c and c[-1] == 0:
        c.pop()
    if not c:
        return 0
    if len(c) == 1:
        return 1 if c[0] > 0 else -1
    if len(c) % 2 == 0:
        return 0      # odd degree: a real root
    if c[0] == 0:
        return 0
    roots = _api._core.real_root_intervals([str(t) for t in c])
    if roots:
        return 0
    return 1 if c[-1] > 0 else -1


def _definite_sign(form, w):
    """+1 or -1 when the quasi-homogeneous form (rational coefficients, two variables, weights w) is positive
    resp. negative at every real point except the origin; 0 when it is not (or cannot be shown to be)."""
    n = len(w)
    if n == 2:
        a, b = w
        signs = set()
        for sx in (1, -1):
            col = {}
            for (i, j), c in form.items():
                col[j] = col.get(j, 0) + c * (sx ** i)
            m = max(col) if col else 0
            s = _univariate_positive([col.get(j, Fraction(0)) for j in range(m + 1)])
            if s == 0:
                return 0
            signs.add(s)
        # x = 0 points (0, +-1)
        c0 = {j: c for (i, j), c in form.items() if i == 0}
        if not c0:
            return 0
        for sy in (1, -1):
            v = sum(c * (sy ** j) for j, c in c0.items())
            if v == 0:
                return 0
            signs.add(1 if v > 0 else -1)
        return signs.pop() if len(signs) == 1 else 0
    # n >= 3: a positive diagonal form (sum of even powers with a pure power of every variable)
    pure = [False] * n
    sg = {1 if c > 0 else -1 for c in form.values()}
    if len(sg) != 1:
        return 0
    for k, c in form.items():
        if any(i % 2 for i in k):
            return 0
        nz = [t for t, i in enumerate(k) if i]
        if len(nz) == 1:
            pure[nz[0]] = True
    return sg.pop() if all(pure) else 0


def _newton_weights(terms, nvars):
    """Weights (alpha, beta) of the compact edges of the lower-left Newton polygon (two variables), plus (1,..,1)."""
    cands = [tuple([1] * nvars)]
    if nvars != 2:
        return cands
    pts = sorted(terms)
    # lower convex hull of the exponent set restricted to the "staircase" (i increasing, j decreasing)
    stair, best = [], None
    for i, j in pts:
        if best is None or j < best:
            stair.append((i, j))
            best = j
    hull = []
    for p in stair:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    for (i1, j1), (i2, j2) in zip(hull, hull[1:]):
        a, b = j1 - j2, i2 - i1
        g = gcd(a, b)
        if a > 0 and b > 0:
            cands.append((a // g, b // g))
    return list(dict.fromkeys(cands))


def _form_value(form, point):
    return sum(c * Fraction(point[0]) ** i * Fraction(point[1]) ** j for (i, j), c in form.items())


def _prove(N, D, nvars):
    """Weighted-bound proof for polynomial N / D at the origin: ('finite', c) | ('inf', sign) | None."""
    for w in _newton_weights(D, nvars):
        d, Dw = _lowest(D, w)
        s = _definite_sign(Dw, w)
        if s == 0:
            continue
        if not N:
            return ("finite", Fraction(0))
        n, Nw = _lowest(N, w)
        if n > d:
            return ("finite", Fraction(0))
        if n == d:
            # N_w = c D_w ?
            k0 = next(iter(Dw))
            c = Nw.get(k0, Fraction(0)) / Dw[k0]
            if set(Nw) <= set(Dw) and all(Nw.get(k, Fraction(0)) == c * v for k, v in Dw.items()):
                return ("finite", c)
            continue
        sn = _definite_sign(Nw, w)
        if sn != 0:
            return ("inf", sn * s)
    return None


def _taylor_forms(e, vars_, K, ctx):
    """Homogeneous Taylor parts {degree: polynomial} of an analytic e up to degree K, via a scaling parameter."""
    t = _api.symbol("wsMlT", ctx)
    sub = {v: t * v for v in vars_}
    s = _api.series(_api.substitute(e, sub), t, 0, K)
    if hasattr(s, "parts"):
        raise UnsupportedDomainError("not analytic")
    if s.prefactor != 1 or s.den != 1 or s.valuation < 0:
        raise UnsupportedDomainError("not analytic")
    out = {}
    for p, c in s.terms():
        if p.denominator != 1:
            raise UnsupportedDomainError("not analytic")
        out[int(p)] = c
    return out


# ------------------------------------------------------------------------------------ path tests


def _path_limit(f, vars_, subs, t, side):
    """One-variable limit of f along vars = subs(t), t -> 0 (side +1 above, -1 below, 0 both)."""
    g = _api.substitute(f, {v: s for v, s in zip(vars_, subs)})
    return _api.limit(g, t, 0, {1: "+", -1: "-", 0: "both"}[side])


def _paths(vars_, ctx, extra):
    """Yield (description, [expression in t for each var], side)."""
    t = _api.symbol("wsMlP", ctx)
    n = len(vars_)
    names = [v.name for v in vars_]
    if n == 1:
        return t, []
    out = []
    for m in _LINE_SLOPES:
        mq = _q(m)
        out.append((f"{names[1]} = {m}*{names[0]}", [t, mq * t] + [t] * (n - 2), 0))
    out.append((f"{names[0]} = 0", [0 * t, t] + [t] * (n - 2), 0))
    if n == 2:
        for k in _POWERS:
            for m in (1, -1, 2, Fraction(1, 2)):
                mq = _q(m)
                out.append((f"{names[1]} = {m}*{names[0]}^{k}", [t, mq * t ** k], 0))
                out.append((f"{names[0]} = {m}*{names[1]}^{k}", [mq * t ** k, t], 0))
        for (a, b, c) in extra:     # curves y = c x^(b/a) from the Newton polygon edges (t^a, c t^b)
            out.append((f"{names[1]} = {c}*{names[0]}^({b}/{a})", [t ** a, _q(c) * t ** b], 0))
            for j in (1, 2, 3):     # and their perturbations y = c x^(b/a) + m x^((b+j)/a)
                for m in (1, -1):
                    out.append((f"{names[1]} = {c}*{names[0]}^({b}/{a}) + {m}*{names[0]}^({b + j}/{a})",
                                [t ** a, _q(c) * t ** b + m * t ** (b + j)], 0))
    return t, out


def _real_rational_roots(form_col):
    """Rational real roots of the polynomial with ascending coefficient dict {j: c} (candidates by the rational
    root theorem on the cleared integer polynomial)."""
    if not form_col:
        return []
    m = max(form_col)
    c = [form_col.get(j, Fraction(0)) for j in range(m + 1)]
    lo = 0
    while lo < len(c) and c[lo] == 0:
        lo += 1
    c = c[lo:]
    if len(c) < 2:
        return []
    den = 1
    for t in c:
        den = den * t.denominator // gcd(den, t.denominator)
    ic = [int(t * den) for t in c]
    out = set()
    a0, an = abs(ic[0]), abs(ic[-1])
    if a0 == 0 or an == 0 or a0 > 10 ** 6 or an > 10 ** 6:
        return []
    ps = [p for p in range(1, int(a0 ** 0.5) + 2) if a0 % p == 0]
    ps = sorted(set(ps + [a0 // p for p in ps]))
    qs = [q for q in range(1, int(an ** 0.5) + 2) if an % q == 0]
    qs = sorted(set(qs + [an // q for q in qs]))
    for p in ps:
        for q in qs:
            for s in (1, -1):
                r = Fraction(s * p, q)
                if sum(ic[k] * r ** k for k in range(len(ic))) == 0:
                    out.add(r)
    return sorted(out)


def _admissible(subs, t, at_inf):
    """Every coordinate at infinity (u = 1/x with u -> 0+) must be positive along the path for t > 0 small."""
    for e, inf in zip(subs, at_inf):
        if not inf:
            continue
        try:
            v = _api.substitute(e, {t: _api.rational(1, 10)})
            if not (v.kind == "number" and Fraction(v.to_python()) > 0):
                return False
        except Exception:
            return False
    return True


def _find_witnesses(f, vars_, ctx, edge_curves, at_inf):
    """Evaluate the path families; returns (list of _Witness with a decided limit)."""
    t, paths = _paths(vars_, ctx, edge_curves)
    wit = []
    one_sided = any(at_inf)
    for desc, subs, side in paths:
        if one_sided:
            if not _admissible(subs, t, at_inf):
                continue
            side = 1
        try:
            v = _path_limit(f, vars_, subs, t, side)
        except Exception:
            continue
        if _decided(v):
            wit.append(_Witness(desc, v))
    return wit


def _disagreement(wit):
    """Two witnesses with different limits (finite/finite different, or finite/infinite), else None."""
    for i, a in enumerate(wit):
        for b in wit[i + 1:]:
            if not _same(a.limit, b.limit):
                return a, b
    return None


# ------------------------------------------------------------------------------------- entry point


def limit_multivariate(f, point, report=False):
    """Limit of ``f`` as several variables tend to a point. ``point`` is a list of ``(variable, value)`` pairs
    (values: numbers, expressions, ``oo`` or ``-oo``). Returns the value, ``oo``/``-oo``, ``Indeterminate`` when
    two paths with different limits are found, or ``Unknown`` when neither a proof nor a refutation was found.
    With ``report=True`` returns ``(value, info)`` where ``info`` has the keys ``method``, ``witnesses`` (a list
    of {"path", "limit"}) and, for an Indeterminate result, ``refutation`` (the two disagreeing paths)."""
    pairs = [(v, a) for v, a in point]
    if not pairs:
        raise ValueError("limit_multivariate needs at least one variable")
    ctx = pairs[0][0].context
    f = _api._as_expr(f, ctx)
    if len(pairs) == 1:
        r = _api.limit(f, pairs[0][0], pairs[0][1])
        return (r, {"method": "univariate", "witnesses": []}) if report else r
    vars_ = [v for v, _ in pairs]
    g, _ = _shift_to_origin(f, pairs)
    # at an infinite point the shifted variable tends to 0 from one side only
    info = {"method": None, "witnesses": []}
    try:
        res = _decide(g, vars_, pairs, ctx, info)
    except UnsupportedDomainError:
        res = _api.Unknown
    return (res, info) if report else res


def _decide(g, vars_, pairs, ctx, info):
    n = len(vars_)
    sides = [1 if a is _api.oo else -1 if a is _api._minus_oo else 0 for _, a in pairs]
    # a variable at +-oo, x = +-1/u: the new variable u tends to 0 through positive resp. negative values; keep the
    # paths on that side by restricting to the corresponding half-line
    one_sided = any(sides)
    at_inf = [bool(q) for q in sides]
    # --- 1. continuity: numerator and denominator are built from continuous functions and the denominator
    #        does not vanish at the origin
    num, den = _numden(g)
    dterms = _poly_terms(den, vars_)
    if _continuous_at_origin(num, den, vars_):
        info["method"] = "continuity"
        return _api.substitute(g, {x: 0 for x in vars_})
    # --- 2. polynomial quotient: Newton polygon weights, edge curves, proof
    nterms = _poly_terms(num, vars_) if den is not None else None
    edge_curves = []
    if dterms is not None and nterms is not None and n == 2:
        for w in _newton_weights(dterms, 2):
            d, Dw = _lowest(dterms, w)
            col = {}
            for (i, j), c in Dw.items():
                col[j] = col.get(j, 0) + c
            for r in _real_rational_roots(col):
                if r != 0:
                    edge_curves.append((w[0], w[1], r))
    wit = _find_witnesses(g, vars_, ctx, edge_curves, at_inf)
    if not one_sided:
        wit += _iterated(g, vars_)
    uniq = []     # one witness per distinct limit value
    for w in wit:
        if not any(_same(w.limit, u.limit) for u in uniq):
            uniq.append(w)
    info["witnesses"] = [w.as_dict() for w in uniq]
    dis = _disagreement(wit)
    if dis is not None:
        info["method"] = "paths"
        info["refutation"] = [dis[0].as_dict(), dis[1].as_dict()]
        return _api.Indeterminate
    if dterms is not None and nterms is not None:
        pr = _prove(nterms, dterms, n)
        if pr is not None:
            info["method"] = "weighted-bounds"
            if pr[0] == "finite":
                c = pr[1]
                return _api.rational(c.numerator, c.denominator)
            return _api.oo if pr[1] > 0 else _api._minus_oo
    # --- 3a. polar coordinates (two variables): the expansion in r has bounded trigonometric coefficients
    if n == 2 and not one_sided:
        r = _prove_polar(g, vars_, ctx, info)
        if r is not None:
            return r
    # --- 3. quotient of analytic functions: homogeneous Taylor parts (weights 1)
    if den is not None:
        r = _prove_analytic(num, den, vars_, ctx, info)
        if r is not None:
            return r
    return _api.Unknown


_CONTINUOUS = {"sin", "cos", "exp", "atan", "sinh", "cosh", "tanh", "asinh", "abs", "sqrt"}


def _continuous_at_origin(num, den, vars_):
    """True when num and den are polynomial-like (sums, products, positive integer or rational powers of
    continuous functions, whitelisted functions) and den(0) is a nonzero number."""
    def ok(e):
        if e.kind in ("number", "symbol", "constant"):
            return True
        if e.kind in ("add", "mul"):
            return all(ok(a) for a in e.args)
        if e.kind == "pow":
            b, p = e.args
            if p.kind == "number" and _api.limit_sign(p) > 0 if hasattr(_api, "limit_sign") else p.kind == "number" and Fraction(p.to_python()) > 0:
                return ok(b)
            return False
        if e.kind == "call" and e.name in _CONTINUOUS:
            return all(ok(a) for a in e.args)
        return False
    if not (ok(num) and ok(den)):
        return False
    try:
        d0 = _api.substitute(den, {x: 0 for x in vars_})
        return d0.kind == "number" and Fraction(d0.to_python()) != 0
    except Exception:
        return False


def _prove_polar(g, vars_, ctx, info, extra=2):
    """x = r cos(th), y = r sin(th): f = c_k(th) r^k + ... with every coefficient up to order k + extra a
    polynomial in cos(th), sin(th) (bounded uniformly in th): the limit is the constant term when k >= 0 and the
    coefficients up to k are constants; for k > 0 it is 0."""
    x, y = vars_
    r = _api.symbol("wsMlR", ctx)
    C, S = _api.symbol("wsMlC", ctx), _api.symbol("wsMlS", ctx)
    th = _api.symbol("wsMlTh", ctx)
    h = _api.substitute(g, {x: r * _api.cos(th), y: r * _api.sin(th)})
    try:
        ser = _api.series(h, r, 0, 4 + extra)
    except Exception:
        return None
    if hasattr(ser, "parts") or ser.prefactor != 1 or ser.den != 1:
        return None
    terms = list(ser.terms())
    if not terms:
        return None
    coefs = []
    for p, c in terms:
        c = _api.replace(c, _api.cos(th) ** 2 + _api.sin(th) ** 2, 1)
        c = _api.replace(_api.replace(c, _api.cos(th), C), _api.sin(th), S)
        if th in _api._core.free_symbols(c) or r in _api._core.free_symbols(c):
            return None
        try:
            _api.coefficients(c, [C, S])
        except UnsupportedDomainError:
            return None
        coefs.append((p, c))
    p0, c0 = coefs[0]
    if p0 < 0:
        return None
    if p0 > 0:
        info["method"] = "polar-bounds"
        return _api.number(0)
    # constant term: it must not depend on the direction
    if C in _api._core.free_symbols(c0) or S in _api._core.free_symbols(c0):
        return None
    for p, c in coefs[1:]:
        if p > 0:
            break
        return None
    info["method"] = "polar-bounds"
    return c0


def _numden(g):
    t = _api.together(g)
    return _api.numerator(t), _api.denominator(t)


def _iterated(g, vars_):
    """Iterated limits in the given and the reversed order (n = 2 only)."""
    if len(vars_) != 2:
        return []
    out = []
    x, y = vars_
    for a, b in ((x, y), (y, x)):
        try:
            inner = _api.limit(g, b, 0)
            if not _decided(inner) or inner is _api.zoo:
                continue
            outer = _api.limit(inner, a, 0) if not _is_inf(inner) else inner
        except Exception:
            continue
        if _decided(outer):
            out.append(_Witness(f"lim {a.name}->0 of lim {b.name}->0", outer))
    return out


def _prove_analytic(num, den, vars_, ctx, info, K=8):
    n = len(vars_)
    try:
        tn = _taylor_forms(num, vars_, K, ctx)
        td = _taylor_forms(den, vars_, K, ctx)
    except (UnsupportedDomainError, Exception):
        return None
    if not td:
        return None
    q = min(td)
    if q >= K:
        return None
    Dq = _poly_terms(td[q], vars_)
    if Dq is None:
        return None
    s = _definite_sign(Dq, tuple([1] * n))
    if s == 0:
        return None
    if not tn:
        info["method"] = "taylor-bounds"
        return _api.number(0)
    p = min(tn)
    Np = _poly_terms(tn[p], vars_)
    if Np is None:
        return None
    info["method"] = "taylor-bounds"
    if p > q:
        return _api.number(0)
    if p == q:
        k0 = next(iter(Dq))
        c = Np.get(k0, Fraction(0)) / Dq[k0]
        if set(Np) <= set(Dq) and all(Np.get(k, Fraction(0)) == c * v for k, v in Dq.items()):
            # the difference N - c D has Taylor order > q (analytic), so the quotient tends to c
            return _api.rational(c.numerator, c.denominator)
        return None
    sn = _definite_sign(Np, tuple([1] * n))
    if sn != 0:
        return _api.oo if sn * s > 0 else _api._minus_oo
    return None
