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
from . import torsion as T
from .elliptic import _NotElliptic, _value

__all__ = ["integrate_algebraic", "integrate_trig", "pseudoelliptic"]


def integrate_algebraic(f, x, sample):
    """An antiderivative of f (a sum of R(x) prod sqrt(P_j)^(+-1) terms) valid around the sample point
    (a dict with a value for x and the parameters); None when f is not of this kind."""
    if len(_DEPTH) >= _MAX_DEPTH:                     # substitutions recurse (trig -> algebraic -> definite -> ...)
        return None
    _DEPTH.append(True)
    try:
        return _integrate_algebraic_top(f, x, sample)
    finally:
        _DEPTH.pop()


_DEPTH = []
_MAX_DEPTH = 6


def _integrate_algebraic_top(f, x, sample):
    f = api._as_expr(f)
    f, back, sample = _constant_radicals(f, x, sample)
    back2 = {}
    with E.region({x}):
        F = _integrate_algebraic(f, x, sample)
        if F is None:
            # second try: irreducible quartic radicands split into real quadratics over Q(sqrt d) (r = sqrt d a
            # parameter: the torsion test does not decide with it, so only after the plain attempt)
            f2, back2, sample2 = _split_quartics(f, x, sample)
            if back2:
                f, sample = f2, sample2
                back = {**back, **back2}
                F = _integrate_algebraic(f, x, sample)
        if F is None:
            return None
        if back:
            F = api.substitute(F, back)
            sample = {k: v for k, v in sample.items() if k not in back}
        F = _drop_constants(F, x)
        try:
            C = _drop_constants(E.compact(F, sample), x)
            if api.leaf_count(C) < api.leaf_count(F) and E._evaluable(C, sample):
                F = C
        except Exception:  # noqa: BLE001
            pass
    if back2 and api.leaf_count(F) > 1500:
        return None          # a quartic split over Q(sqrt d) with a third-kind part: complex Carlson forms, huge and local
    return F


def piecewise_antiderivative(f, x, sample, F0):
    """The antiderivative of f = R(x, sqrt(P)) (no parameters) on every interval of its real domain, as a piecewise
    function of x: F0 (computed at the sample) holds on the interval of the sample only, so the intervals between
    the real roots of the radicands and the poles are each integrated at their own sample point (the formulas
    differ: Legendre's amplitude and the orientation of the radicals depend on the interval). The boundaries are
    the real roots of the irreducible factors (rational, or of degree 2 as surds). None when f has parameters,
    a factor of degree >= 3 has a real root (no exact boundary), there is a single interval, an interval fails, or
    the results coincide (then F0 stands for all of them)."""
    from .calculus import _walk
    if len(api.free_symbols(f) - {x}) or sample is None or x not in sample:
        return None
    polys = {}
    terms = api.expand(f) if f.kind == "add" else f
    try:
        for t in (terms.args if terms.kind == "add" else [terms]):
            R, bases = E._split(t, x)
            cands = list(bases) + [api.denominator(api.together(R))]
            for b in cands:
                if x not in api.free_symbols(b):
                    continue
                fb = api.factor(api.together(b))
                for g in (fb.args if fb.kind == "mul" else [fb]):
                    if g.kind == "pow" and g.args[1].is_number():
                        g = g.args[0]
                    if x in api.free_symbols(g):
                        polys[str(_monic(g, x))] = _monic(g, x)
    except (_NotElliptic, ZeroDivisionError):
        return None
    roots = []                                           # (float, expr)
    zero = api._as_expr(0)
    for g in polys.values():
        co = api.coefficients(api.expand(g), x)
        deg = max(co)
        if any(not (v.is_number() and _is_rational(v)) for v in co.values()):
            return None
        if deg == 1:
            r = api.cancel(-co.get(0, zero))
            roots.append((float(_value(r, {}).real), r))
        elif deg == 2:
            b1, c0 = co.get(1, zero), co.get(0, zero)
            disc = b1 ** 2 - 4 * c0
            if _value(disc, {}).real > 0:
                sd = api.sqrt(disc)
                for sg in (1, -1):
                    r = (-b1 + sg * sd) / 2
                    roots.append((float(_value(r, {}).real), r))
        elif deg >= 3:
            import numpy as np
            rts = np.roots([float(_value(co.get(k, zero), {}).real) for k in range(deg, -1, -1)])
            if any(abs(z.imag) < 1e-9 * max(1, abs(z)) for z in rts):
                return None
    roots.sort(key=lambda r: r[0])
    uniq = []
    for fl, r in roots:
        if not uniq or fl - uniq[-1][0] > 1e-9:
            uniq.append((fl, r))
    if not uniq:
        return None
    bounds = [(float("-inf"), None)] + uniq + [(float("inf"), None)]
    pieces = []
    from fractions import Fraction
    for (lo, lo_e), (hi, hi_e) in zip(bounds[:-1], bounds[1:]):
        if lo == float("-inf") and hi == float("inf"):
            return None
        if lo == float("-inf"):
            cands = [hi - 1, hi - 0.5, hi - 3]
        elif hi == float("inf"):
            cands = [lo + 1, lo + 0.5, lo + 3]
        else:
            m = (lo + hi) / 2
            cands = [m, lo + (hi - lo) / 3, lo + 2 * (hi - lo) / 3]
        sx = None
        for cnd in cands:
            fr = Fraction(cnd).limit_denominator(1 << 12)
            if not lo < float(fr) < hi:
                continue
            xr = api.rational(fr.numerator, fr.denominator)
            try:
                v = complex(api.evaluate(api.substitute(f, {x: xr}), backend="arb", digits=15))
            except Exception:  # noqa: BLE001
                continue
            if abs(v.imag) < 1e-12 and abs(v) < 1e12:
                sx = xr
                break
        if sx is None:
            continue                                     # f not real (radicand negative) on this interval
        pieces.append((lo_e, hi_e, lo, hi, sx))
    if len(pieces) < 2:
        return None
    xs0 = float(_value(sample[x], sample).real)
    out = []
    saved = list(_DECISIONS)
    _DECISIONS.clear()                                   # the pieces' torsion decisions repeat the sample's
    try:
        out = _pieces(f, x, F0, pieces, xs0)
    finally:
        _DECISIONS.extend(saved)
    if out is None:
        return None
    if len({str(Fi) for Fi, c in out}) == 1:
        return None
    return api.piecewise(out, default=api.function("outsideDomain", 0)())


def _pieces(f, x, F0, pieces, xs0):
    out = []
    for lo_e, hi_e, lo, hi, sx in pieces:
        if lo < xs0 < hi and _holds_on_region(F0, f, x, x, (lo, hi), xs0, {}):
            Fi = F0
        elif lo < xs0 < hi:                              # F0 holds near the sample only (a complex-argument Carlson form)
            tt = api.symbol("t" if "t" not in {str(v) for v in api.free_symbols(f)} else "wsHypT")
            Fi = api.function("integral", 4)(api.substitute(f, {x: tt}), tt, sx, x)
        elif _holds_on_region(F0, f, x, x, (lo, hi), float(sx.to_python()), {}):
            Fi = F0                                      # the formula of the sample holds there too
        else:
            try:
                Fi = integrate_algebraic(f, x, {x: sx})
            except Exception:  # noqa: BLE001
                Fi = None
            if Fi is None:                               # no closed form there: the certified integral from the sample
                tt = api.symbol("t" if "t" not in {str(v) for v in api.free_symbols(f)} else "wsHypT")
                Fi = api.function("integral", 4)(api.substitute(f, {x: tt}), tt, sx, x)
        conds = []
        if lo_e is not None:
            conds.append(api.lt(lo_e, x))
        if hi_e is not None:
            conds.append(api.lt(x, hi_e))
        out.append((Fi, api.and_(*conds) if len(conds) > 1 else conds[0]))
    return out


def _quartic_over_field(g, x):
    """For an irreducible quartic g in x with rational coefficients: (d, F1, F2) with g = lc F1 F2, F1, F2 monic
    quadratics with coefficients in Q(sqrt d) written with r = sqrt(d) as (polynomials in x and the symbol
    returned), found from a rational root y0 of the resolvent cubic y^3 - b y^2 + (a c - 4 e) y - (a^2 e - 4 b e + c^2)
    of the monic quartic x^4 + a x^3 + b x^2 + c x + e; None otherwise."""
    from fractions import Fraction
    try:
        cs = api.coefficients(api.expand(g), x)
        lc = Fraction(str(cs[4]))
        a, b, c, e = (Fraction(str(cs.get(k, 0))) / lc for k in (3, 2, 1, 0))
    except Exception:  # noqa: BLE001
        return None
    if max(cs) != 4:
        return None
    # rational roots of the resolvent (rational root theorem on the integer-scaled cubic)
    k1, k2, k3 = -b, a * c - 4 * e, -(a * a * e - 4 * b * e + c * c)
    roots = []
    y = api.symbol("wsResY")
    cub = api.rational(1) * y ** 3 + api.rational(k1.numerator, k1.denominator) * y ** 2 + \
        api.rational(k2.numerator, k2.denominator) * y + api.rational(k3.numerator, k3.denominator)
    try:
        fl = api.factor(cub)
    except Exception:  # noqa: BLE001
        return None
    for fac in (fl.args if fl.kind == "mul" else [fl]):
        base = fac.args[0] if fac.kind == "pow" else fac
        if y in api.free_symbols(base) and api.degree(api.expand(base), y) == 1:
            cc = api.coefficients(api.expand(base), y)
            roots.append(-Fraction(str(cc.get(0, 0))) / Fraction(str(cc[1])))

    def sqfree(q):
        """(m, d) with q = m^2 d, d a squarefree integer (q rational)."""
        n = q.numerator * q.denominator
        sgn = -1 if n < 0 else 1
        n = abs(n)
        m, p = 1, 2
        while p * p <= n:
            while n % (p * p) == 0:
                n //= p * p
                m *= p
            p += 1
        return Fraction(m, q.denominator), sgn * n
    for y0 in roots:
        D1 = a * a - 4 * b + 4 * y0          # (p - p')^2
        D2 = y0 * y0 - 4 * e                 # (q - q')^2
        parts = [sqfree(D) if D != 0 else (Fraction(0), 1) for D in (D1, D2)]
        ds = {dd for (m, dd), D in zip(parts, (D1, D2)) if D != 0 and dd != 1}
        if len(ds) != 1:
            continue
        d = ds.pop()
        if d < 0:
            continue                         # imaginary quadratic field: no real factorisation
        r = api.symbol(f"wsQuarticR{d}")
        m1, d1 = parts[0]
        m2, d2 = parts[1]
        u = api.rational(m1.numerator, m1.denominator) * (r if d1 == d else 1) if D1 != 0 else api.number(0)
        v = api.rational(m2.numerator, m2.denominator) * (r if d2 == d else 1) if D2 != 0 else api.number(0)
        A = api.rational(a.numerator, a.denominator)
        Y = api.rational(y0.numerator, y0.denominator)
        C = api.rational(c.numerator, c.denominator)
        for sgn in (1, -1):                  # p q' + p' q = c fixes the relative sign
            p1, p2 = (A + u) / 2, (A - u) / 2
            q1, q2 = (Y + sgn * v) / 2, (Y - sgn * v) / 2
            chk = api.expand(p1 * q2 + p2 * q1 - C)
            chk = api.expand(api.substitute(chk, {r: api.sqrt(d)}))
            if chk == 0:
                F1, F2 = x ** 2 + p1 * x + q1, x ** 2 + p2 * x + q2
                return d, r, api.rational(lc.numerator, lc.denominator), F1, F2
    return None


def _split_quartics(f, x, sample):
    """Square roots of irreducible quartics that split into real quadratics over a real quadratic field Q(sqrt d)
    (x^4 + x^3 + x^2 + x + 1 over Q(sqrt 5)): the radicand written as the product of the two quadratics with
    r = sqrt(d) a parameter (the reduction over Q(r) is valid at r = sqrt(d)); (f, {r: sqrt(d)}, sample)."""
    from .calculus import _walk
    reps = {}
    for n in E._pows(f):
        if n.kind == "pow" and E._half_integer(n.args[1]) and x in api.free_symbols(n.args[0]):
            base = api.factor(api.together(n.args[0]))
            for g in (base.args if base.kind == "mul" else [base]):
                gg = g.args[0] if g.kind == "pow" else g
                if x not in api.free_symbols(gg) or api.free_symbols(gg) != {x} or str(gg) in reps:
                    continue
                try:
                    if api.degree(api.expand(gg), x) != 4:
                        continue
                except Exception:  # noqa: BLE001
                    continue
                q = _quartic_over_field(gg, x)
                if q is not None:
                    reps[str(gg)] = (gg, q)
    if not reps:
        return f, {}, sample
    sub = {}
    smp = dict(sample)
    back = {}
    for gg, (d, r, lc, F1, F2) in reps.values():
        sub[gg] = lc * F1 * F2
        smp[r] = api.sqrt(d)
        back[r] = api.sqrt(d)

    def rep(m, new):
        m = api.rebuild(m, new) if new else m
        if m in sub:
            return sub[m]
        return m
    g = _walk(f, rep, {})
    return g, back, smp


def _constant_radicals(f, x, sample):
    """Square roots of parametric quantities free of x (sqrt(b^2 + c^2)) as new parameters r: the reduction over
    Q(parameters) does not know r^2 = b^2 + c^2, and the integrand is valid for an independent r. (f with r,
    {r: sqrt(...)} to substitute back, the sample with r's value)."""
    from .calculus import _walk
    reps = {}
    for n in E._pows(f):
        if (n.kind == "pow" and E._half_integer(n.args[1]) and api.free_symbols(n.args[0])
                and x not in api.free_symbols(n.args[0])):
            base = n.args[0]
            key = str(base)
            if key in reps:
                continue
            try:
                v = _value(base, sample)
            except Exception:  # noqa: BLE001
                return f, {}, sample
            if abs(v.imag) > 1e-30 or v.real <= 0:
                return f, {}, sample
            reps[key] = (base, api.symbol(f"wsCst{len(reps) + 1}"))
    if not reps:
        return f, {}, sample

    def rep(m, new):
        m = api.rebuild(m, new) if new else m
        if m.kind == "pow" and E._half_integer(m.args[1]) and str(m.args[0]) in reps:
            return reps[str(m.args[0])][1] ** int(2 * m.args[1].to_python())
        return m
    g = _walk(f, rep, {})
    back = {r: api.sqrt(base) for base, r in reps.values()}
    smp = dict(sample)
    for base, r in reps.values():
        smp[r] = api.sqrt(api.substitute(base, sample))
    return g, back, smp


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
    if f.kind == "add":                              # one radical part: R(x) / prod sqrt(base)
        try:
            R0, bases0 = E._split(f.args[0], x)
            rad = api._as_expr(1)
            for b in bases0:
                rad = rad * api.sqrt(b)
            num = [api.expand(t * rad) for t in f.args]
            if all(E._rational_in(n, x) for n in num):
                f = api.together(sum(num, api._as_expr(0))) / rad
        except _NotElliptic:
            pass
    if _odd(f, x):                                   # x R(x^2)/sqrt(S(x^2)): u = x^2 halves the degree
        try:
            G = _odd_reduce(f, x, sample)
        except _NotElliptic:
            G = None
        if G is not None:
            return G
    try:
        P = _pseudo_elliptic(f, x, sample)
    except (T.Undecided, _NotElliptic):
        P = None
    if P is not None:
        return P
    try:
        P = _complex_quartic(f, x, sample)
    except (T.Undecided, _NotElliptic, ZeroDivisionError):
        P = None
    if P is not None:
        return P
    try:
        P = _third_kind_one_root(f, x, sample)
    except (T.Undecided, _NotElliptic, ZeroDivisionError):
        P = None
    if P is not None:
        return P
    try:
        data = _radicand(f, x, sample)
    except (_NotElliptic, ZeroDivisionError):
        data = None
    if data is not None and api.degree(data[1], x) >= 5:   # genus >= 2: Hermite reduction, basis integrals left
        from . import hyperelliptic as H
        R0, s0, c0 = data
        if E._even(s0, x):                             # R = even + odd part: the odd part (u = x^2) has half the degree
            Rm = api.substitute(R0, {x: -x})
            Re, Ro = api.cancel((R0 + Rm) / 2), api.cancel((R0 - Rm) / 2)
            if Ro != 0 and Re != 0:
                Go = _odd_reduce(c0 * Ro / api.sqrt(s0), x, sample)
                if Go is not None:
                    He = H.antiderivative(Re, s0, c0, x, sample)
                    return None if He is None else Go + He
        return H.antiderivative(R0, s0, c0, x, sample)
    try:
        R, s, const, factors, quads = _normalize(f, x, sample)
    except _NotElliptic:                             # an irreducible cubic or quartic factor: the one-root loop
        try:
            F = _third_kind_one_root(f, x, sample, require_third=False)
        except (T.Undecided, ZeroDivisionError):
            F = None
        if F is None:
            raise
        return F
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
        try:
            F = _elliptic(f, x, sample, factors)
        except _NotElliptic:
            F = None
        if F is None:                                # irrational real root (no Carlson base point): the one-root loop
            try:
                F = _third_kind_one_root(f, x, sample, require_third=False)
            except (T.Undecided, ZeroDivisionError):
                F = None
        if F is None:
            raise _NotElliptic()
        return F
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
    region = (max([p[0] for p in points if p[0] < xv - 1e-12], default=float("-inf")),
              min([p[0] for p in points if p[0] > xv + 1e-12], default=float("inf")))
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
            if v is not None and not _amplitudes_ok(v, x, region, sample):
                v = E.definite(g, t, lo, hi, smp, form="carlson")   # Legendre's amplitude passes pi/2 there
        except Exception:  # noqa: BLE001 - the other side
            v = None
        if v is not None and (best is None or api.leaf_count(v) < api.leaf_count(best)):
            best = sgn * v
    if E._even(g, t):                                   # base 0: an odd function of x, valid on both sides of 0
        try:                                            # (F(asin x | m), E(asin x | m))
            between = [p for p in points if min(0, xv) - 1e-12 <= p[0] <= max(0, xv) + 1e-12]
            if not between and abs(_value(api.substitute(g, {t: 0}), sample)) < float("inf"):
                if _value(xs, sample).real > 0:
                    v = E.definite(g, t, api._as_expr(0), x, smp)
                else:
                    v = E.definite(g, t, x, api._as_expr(0), smp)
                    v = None if v is None else -v
                v = None if v is None else _oddify(v, x, sample)
                # the region (between the nearest roots and poles) contains 0: forms from a root on one side of 0
                # (through t = x^2) are even in x and hold on that side only; the odd form holds on all of it
                if v is not None:
                    best = v
        except Exception:  # noqa: BLE001
            pass
    if best is None and (region[1] == float("inf") or region[0] == float("-inf")):
        # the nearest root lies beyond a pole: the unbounded end of the region as the base point (Carlson's forms for
        # an infinite limit are real and continuous on the whole region)
        for lo, hi, sgn in ((x, api.oo, -1), (-api.oo, x, 1)):
            if (lo is x and region[1] != float("inf")) or (hi is x and region[0] != float("-inf")):
                continue
            try:
                v = E.definite(g, t, lo, hi, smp)
            except Exception:  # noqa: BLE001
                v = None
            if v is not None and _holds_on_region(sgn * v, g, t, x, region, xv, smp):
                best = sgn * v
                break
    if best is None:
        # no real root (complex roots only): from a rational point below the sample (above the real poles
        # below it); valid above it
        import math
        from fractions import Fraction
        below = [p[0] for p in points if p[0] < xv]
        x0 = Fraction(math.floor(xv * 64) - 1, 64)
        if below and max(below) >= x0:
            x0 = Fraction((max(below) + xv) / 2).limit_denominator(1 << 20)
        x0 = api.rational(x0.numerator, x0.denominator)
        best = E.definite(g, t, x0, x, smp, signed=True)       # two-sided Carlson forms
    if best is None:
        return None
    return alg + const * best


def _holds_on_region(F, g, t, x, region, xv, smp, tol=1e-9):
    """F (an antiderivative in x of g(t)) agrees with certified quadrature of g between points of the region
    (lo, hi): complex-argument Carlson forms can hold near the base point only. A coarse grid, geometric towards
    unbounded ends; the poles of g are not on the open region."""
    from fractions import Fraction
    from .integration import integrate_numeric
    lo, hi = region
    fin = lambda v: v not in (float("inf"), float("-inf"))
    if fin(lo) and fin(hi):
        pts = [lo + (hi - lo) * f for f in (0.05, 0.25, 0.5, 0.75, 0.95)]
    elif fin(lo):
        pts = [lo + 0.05 * (xv - lo) if xv > lo else lo + 0.5] + [xv, xv + 4, xv + 100]
    elif fin(hi):
        pts = [xv - 100, xv - 4, xv, hi - 0.05 * (hi - xv) if hi > xv else hi - 0.5]
    else:
        pts = [xv - 50, xv - 1, xv, xv + 1, xv + 50]
    pts = sorted({Fraction(p).limit_denominator(1 << 10) for p in pts if (not fin(lo) or p > lo) and (not fin(hi) or p < hi)})
    if len(pts) < 3:
        return True
    par = {k: v for k, v in smp.items() if k != x}
    try:
        vals = [complex(api.evaluate(api.substitute(F, {**par, x: api.rational(p.numerator, p.denominator)}),
                                     backend="arb", digits=15)) for p in pts]
        gp = api.substitute(g, par) if par else g
        for k in range(len(pts) - 1):
            a, b = pts[k], pts[k + 1]
            q = _quick_quadrature(gp, t, a, b, tol)     # ~1 ms instead of 7 ms; None when its error estimate is large
            if q is None:
                q = complex(integrate_numeric(gp, t, api.rational(a.numerator, a.denominator),
                                              api.rational(b.numerator, b.denominator), 15))
            if abs(vals[k + 1] - vals[k] - q) > tol * max(1.0, abs(q)):
                return False
    except Exception:  # noqa: BLE001
        return False
    return True


def _quick_quadrature(g, t, a, b, tol):
    """int_a^b g dt by the double-exponential rule (_core.integrate_de, an estimate with its error bound, ~1 ms),
    or None when the estimated error is above tol/100 (relative): the caller then runs the certified quadrature
    (integrate_numeric, ~7 ms). _holds_on_region asks whether F's increment is the integral or a branch of F jumps
    in between; a jump is of order |F|, far above the estimate's error."""
    from .integration import _core as _c
    try:
        r = _c.integrate_de(g, t, api.rational(a.numerator, a.denominator), api.rational(b.numerator, b.denominator), 15)
    except Exception:  # noqa: BLE001
        return None
    q = complex(r[2], r[3])
    if not (r[4] == r[4]) or r[4] > tol / 100 * max(1.0, abs(q)):
        return None
    return q


def _amplitudes_ok(v, x, region, sample, N=64):
    """Legendre forms F(asin(sqrt S)), E(...), Pi(...) hold while the amplitude stays below pi/2: S < 1 on the
    open region (lo, hi) of x (sampled; infinite ends by a geometric grid)."""
    import math
    amps = [n.args[-2] for n in E._calls(v) if n.name in ("ellipticF", "ellipticE", "ellipticPi") and len(n.args) >= 2]
    amps = [a for a in amps if x in api.free_symbols(a) and a.kind == "call" and a.name == "asin"]
    if not amps:
        return True
    lo, hi = region
    xv = _value(sample[x], sample).real
    pts = []
    for k in range(1, N):
        f = k / N
        if math.isfinite(lo) and math.isfinite(hi):
            pts.append(lo + (hi - lo) * f)
        elif math.isfinite(lo):
            pts.append(lo + (xv - lo) * f if k < N // 2 else xv + 2.0 ** (k - N // 2) - 1)
        elif math.isfinite(hi):
            pts.append(hi - (hi - xv) * f if k < N // 2 else xv - 2.0 ** (k - N // 2) + 1)
        else:
            pts.append(xv + (2.0 ** (abs(k - N // 2) / 4) - 1) * (1 if k > N // 2 else -1))
    par = {kk: vv for kk, vv in sample.items() if kk != x}
    from fractions import Fraction
    for a in amps:
        S = api.expand(a.args[0] ** 2)
        for p in pts:
            if not (lo < p < hi):
                continue
            pq = Fraction(p).limit_denominator(1 << 20)
            try:
                sv = _value(api.substitute(S, {**par, x: api.rational(pq.numerator, pq.denominator)}), {})
            except Exception:  # noqa: BLE001
                continue
            if abs(sv.imag) < 1e-9 and sv.real >= 1 - 1e-12:
                return False
    return True


def _oddify(v, x, sample):
    """v (an integral from 0 to x of an even integrand, valid on the side of 0 of the sample) as an odd function
    of x: sqrt(x^(2k) C) -> sgn x^k sqrt(C) with the sign at the sample; None unless the result is odd."""
    from .calculus import _walk
    xv = _value(sample[x], sample).real
    sg = 1 if xv > 0 else -1

    def xpower(e):
        tb = api.factor(api.together(e))
        k, rest = 0, api._as_expr(1)
        for g in (tb.args if tb.kind == "mul" else [tb]):
            p = 1
            if g.kind == "pow" and g.args[1].is_number():
                g, p = g.args[0], int(g.args[1].to_python())
            if g == x:
                k += p
            else:
                rest = rest * g ** p
        return k, rest

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("carlsonRF", "carlsonRC", "carlsonRD", "carlsonRJ"):
            # homogeneity: R(x^e a) = |x|^(e deg) R(a), deg -1/2 (R_F, R_C) or -3/2 (R_D, R_J)
            parts = [xpower(a) for a in n.args]
            e = parts[0][0]
            if e and e % 2 == 0 and all(p[0] == e for p in parts):
                deg2 = -1 if n.name in ("carlsonRF", "carlsonRC") else -3
                return (sg * x) ** (e * deg2 // 2) * api.rebuild(n, [p[1] for p in parts])
            return n
        if n.kind == "pow" and E._half_integer(n.args[1]) and x in api.free_symbols(n.args[0]):
            base, q = n.args
            tb = api.factor(api.together(base))
            k = 0
            rest = api._as_expr(1)
            for g in (tb.args if tb.kind == "mul" else [tb]):
                e = 1
                if g.kind == "pow" and g.args[1].is_number():
                    g, e = g.args[0], int(g.args[1].to_python())
                if g == x:
                    k += e
                else:
                    rest = rest * g ** e
            if k and k % 2 == 0:
                return (sg * x) ** (k * q) * rest ** q if (k * q).is_number() and api.denominator(k * q) == 1 else n
        return n
    w = _walk(v, visit, {})
    try:
        par = {kk: vv for kk, vv in sample.items() if kk != x}
        a = _value(api.substitute(w, {**par, x: sample[x]}), {})
        b = _value(api.substitute(w, {**par, x: -sample[x]}), {})
        if abs(a + b) > 1e-12 * max(1, abs(a)) or abs(a - _value(api.substitute(v, {**par, x: sample[x]}), {})) > 1e-12 * max(1, abs(a)):
            return None
    except Exception:  # noqa: BLE001
        return None
    return w


def _odd_reduce(f, x, sample):
    """f odd in x with an even radicand: int f dx = int f(sqrt(u))/(2 sqrt(u)) du at u = x^2 (half the degree),
    or None."""
    u = api.symbol("wsAlgW")
    try:                                              # R(x)/x is even: a rational function of u = x^2
        R, bases = E._split(f, x)
        Rc = api.cancel(api.together(R / x))
        g = api.cancel(api.substitute(Rc, {x: api.sqrt(u)})) / 2
        for b in bases:
            g = g / api.sqrt(api.expand(api.substitute(b, {x: api.sqrt(u)})))
        if any(n.kind == "pow" and api.free_symbols(n.args[0]) == {u} and n.args[0] == u and E._half_integer(n.args[1])
               for n in E._pows(g)):
            raise _NotElliptic()
    except _NotElliptic:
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
    if F.kind == "add" and all(x in api.free_symbols(t) for t in F.args):
        return F                                       # nothing to drop: no expansion of the products
    F = api.expand(F) if F.kind == "add" else F
    if F.kind != "add":
        return F
    return sum((t for t in F.args if x in api.free_symbols(t)), api._as_expr(0))


# ---------------------------------------------------------------- pseudo-elliptic integrals (the torsion test)

_DECISIONS = []         # pseudoelliptic() in progress: lists receiving the decisions of the parts


def pseudoelliptic(f, x, sample=None):
    """The pseudo-elliptic decision for int f dx, f = R(x, sqrt(P)) with deg P = 3 or 4 (rational
    coefficients): {"elementary": True | False | None, "orders": torsion orders of the residue classes,
    "antiderivative": an antiderivative or None}. True: elementary (logarithms of algebraic functions plus an
    algebraic part); False: not elementary (a residue divisor of infinite order, or a first- or second-kind
    part left after the logarithms); None: not decided (parameters, residue fields beyond degree 4)."""
    from .calculus import _algebraic_antiderivative
    f, x = api._as_expr(f), api._as_expr(x)
    rec = []
    _DECISIONS.append(rec)
    try:
        if sample is None:
            F = _algebraic_antiderivative(f, x, None, guard=False)
        else:
            F = integrate_algebraic(f, x, sample)
    finally:
        _DECISIONS.remove(rec)
    decisions = [d for d in rec if d["degree"] in (3, 4)]
    if not decisions:
        elementary = None
    elif any(d["elementary"] is False for d in decisions):
        elementary = False
    elif all(d["elementary"] is True for d in decisions):
        elementary = True
    else:
        elementary = None
    orders = [n for d in decisions for n in d.get("orders", [])]
    return {"elementary": elementary, "orders": orders, "antiderivative": F,
            "conditions": [c for d in decisions for c in d.get("conditions", [])],
            "special": [c for d in decisions for c in d.get("special", [])]}


def _decide(s, x, elementary, orders=(), conditions=(), special=()):
    for rec in _DECISIONS:
        rec.append({"radicand": s, "degree": api.degree(s, x), "elementary": elementary, "orders": list(orders),
                    "conditions": list(conditions), "special": list(special)})


def _rational_radicand(f, x, sample):
    """f = const * R(x) / sqrt(s), s squarefree with rational coefficients, positive at the sample (its irreducible
    factors oriented and registered as region factors), R rational over Q: (R, s, const), or None."""
    R, bases = E._split(f, x)
    if api.free_symbols(R) - {x}:
        return None
    const = api._as_expr(1)
    s = api._as_expr(1)
    for base in bases:
        if api.free_symbols(base) - {x}:
            return None
        k = api._as_expr(1)
        t = api.factor(api.together(base))
        for g in (t.args if t.kind == "mul" else [t]):
            m = 1
            if g.kind == "pow" and g.args[1].is_number() and api.denominator(g.args[1]) == 1:
                g, m = g.args[0], int(g.args[1].to_python())
            if x not in api.free_symbols(g):
                k = k * g ** m
                continue
            gv = _value(g, sample)
            if abs(gv.imag) > 1e-30 or gv.real == 0:
                return None
            sig = 1 if gv.real > 0 else -1
            gg = api.expand(sig * g)
            E._register(gg)
            k = k * api._as_expr(sig) ** m
            R = R * gg ** ((1 - m) // 2 if m % 2 else -m // 2)
            if m % 2:
                s = s * gg
        kv = _value(k, sample)
        const = const / (api.sqrt(k) if kv.real > 0 else api.I * api.sqrt(-k))
    s = api.expand(s)
    try:
        co = api.coefficients(s, x)
        if not all(c.is_number() and api.denominator(c).is_number() and _is_rational(c) for c in co.values()):
            return None
    except Exception:  # noqa: BLE001
        return None
    return api.together(R), s, const


def _is_rational(c):
    try:
        v = c.to_python()
    except Exception:  # noqa: BLE001
        return False
    from fractions import Fraction
    return isinstance(v, (int, Fraction))


def _qlist(p, x):
    from fractions import Fraction
    co = api.coefficients(api.expand(p), x)
    if not co:
        return [Fraction(0)]
    return [Fraction(co[k].to_python()) if k in co else Fraction(0) for k in range(max(co) + 1)]


def _qexpr(c, x):
    return sum((api.rational(v.numerator, v.denominator) * x ** k for k, v in enumerate(c) if v), api._as_expr(0))


def _pseudo_elliptic(f, x, sample):
    """int f dx by the torsion test (deg s = 3, 4, rational coefficients): the algebraic part, the logarithms
    of the torsion classes, and (when the remainder is not exact) its first- and second-kind part; None when
    the test does not apply or finds no logarithmic part."""
    data = _rational_radicand(f, x, sample)
    if data is None:
        return _pseudo_elliptic_param(f, x, sample)
    R, s, const = data
    h = api.degree(s, x)
    if h not in (3, 4):
        return None
    B, G = E._reduce(R, s, x, h)
    from fractions import Fraction
    sl = _qlist(s, x)
    alphas, extras = {}, []
    try:
        for kind, coef in B.items():
            if kind in ("one", "x", "x2"):
                alphas[{"one": 0, "x": 1, "x2": 2}[kind]] = Fraction(coef.to_python())
            else:
                extras.append((_qlist(coef, x), _qlist(kind[1], x)))
    except Exception:  # noqa: BLE001 - not rational
        return None
    try:
        parts = T.logarithmic_part(sl, alphas, extras)
    except T.NotTorsion:
        _decide(s, x, False)
        return None
    except T.Undecided:
        _decide(s, x, None)
        return None
    if not parts:                                    # no residues: elementary iff nothing is left
        _decide(s, x, not B)
        return None
    qall = [Fraction(1)]
    for A, q in extras:
        qall = T._qmul(qall, q)
    H = [Fraction(0)]
    for C, n, scale, a, b in parts:
        H = T._qsub(H, [-c for c in T.log_derivative(C, n, scale, a, b, sl, qall)])
    htot = sum((api._as_expr(1) * coef * (x ** {"one": 0, "x": 1, "x2": 2}[kind]) if kind in ("one", "x", "x2")
                else coef / kind[1] for kind, coef in B.items()), api._as_expr(0))
    rem = api.together(htot - _qexpr(H, x) / _qexpr(qall, x))
    B2, G2 = E._reduce(rem, s, x, h) if rem != 0 else ({}, api._as_expr(0))
    if any(kind not in ("one", "x", "x2") for kind in B2):
        return None
    region = _region_bounds(s, [q for A, q in extras], x, sample)
    logs = api._as_expr(0)
    for C, n, scale, a, b in parts:
        L = _log_terms(C, n, scale, a, b, sl, s, x, sample, region)
        if L is None:
            _decide(s, x, not B2, [p[1] for p in parts])
            return None
        logs = logs + L
    _decide(s, x, not B2, [p[1] for p in parts])
    alg = const * (G + G2) * api.sqrt(s)
    if not B2:
        return alg + const * logs
    Bt = sum((coef * x ** {"one": 0, "x": 1, "x2": 2}[kind] for kind, coef in B2.items()), api._as_expr(0))
    try:
        rest = _complex_quartic(Bt / api.sqrt(s), x, sample)
        if rest is None:
            rest = _elliptic(Bt / api.sqrt(s), x, sample, None)
    except _NotElliptic:
        return None
    if rest is None:
        return None
    return alg + const * logs + const * rest


def _spec_parts(R, s, x, t, tv, h):
    """The torsion data of R dx / sqrt(s) at the parameter value t = tv: ("tors", parts) | ("nontors",) |
    ("undecided",) | None (a bad specialisation: degree drop, s not squarefree, a pole at a root, ...)."""
    from fractions import Fraction
    try:
        Ri = api.cancel(api.together(api.substitute(R, {t: tv})))
        si = api.expand(api.substitute(s, {t: tv}))
        if api.degree(si, x) != h or api.discriminant(si, x) == 0:
            return None
        if x in api.free_symbols(api.denominator(Ri)) and api.resultant(api.denominator(Ri), si, x) == 0:
            return None
        B, G = E._reduce(Ri, si, x, h)
        sl = _qlist(si, x)
        alphas, extras = {}, []
        for kind, coef in B.items():
            if kind in ("one", "x", "x2"):
                alphas[{"one": 0, "x": 1, "x2": 2}[kind]] = Fraction(coef.to_python())
            else:
                extras.append((_qlist(coef, x), _qlist(kind[1], x)))
        parts = T.logarithmic_part(sl, alphas, extras)
    except T.NotTorsion:
        return ("nontors",)
    except T.Undecided:
        return ("undecided",)
    except (_NotElliptic, ZeroDivisionError, ValueError, TypeError, AttributeError):
        return None
    return ("tors", parts, bool(B))


def _ratexpr(pq, t):
    p, q = pq
    num = sum((api.rational(c.numerator, c.denominator) * t ** k for k, c in enumerate(p) if c), api._as_expr(0))
    den = sum((api.rational(c.numerator, c.denominator) * t ** k for k, c in enumerate(q) if c), api._as_expr(0))
    return num / den if len(q) > 1 or q[0] != 1 else num


def _pseudo_elliptic_param(f, x, sample, nspec=16):
    """The torsion test for generic values of one parameter t (f = const R(x, t) / sqrt(s(x, t)), deg s = 3, 4, one
    residue class of degree <= 2 in the residue field): the test is run at rational values of t, the class
    (theta, the order n, the function f = a + b y with b monic) is fitted as rational functions of t from the
    values, and the antiderivative is certified exactly over Q(t) (the remainder after the logarithms must reduce
    to d(G y)). A divisor of infinite order at two specialisations proves the integral not elementary for generic t
    (specialisation preserves torsion). None when undecided; conditions on t (the discriminant and the
    denominators of the fits must not vanish) are recorded with the decision."""
    from fractions import Fraction
    syms = api.free_symbols(f) - {x}
    if len(syms) != 1:
        return None
    (t,) = syms
    try:
        data = _radicand(f, x, sample)
    except (_NotElliptic, ZeroDivisionError):
        return None
    if data is None:
        return None
    R, s, const = data
    h = api.degree(s, x)
    if h not in (3, 4) or api.free_symbols(R) - {x, t} or api.free_symbols(s) - {x, t}:
        return None
    if any(n.kind == "pow" and not (n.args[1].is_number() and api.denominator(n.args[1]) == 1)
           for e in (R, s) for n in E._pows(e)):
        return None                                       # radicals in the coefficients: not a rational-function family
    try:
        t0 = Fraction(str(_value(sample[t], sample).real).rstrip("0")) if False else Fraction(sample[t].to_python())
    except Exception:  # noqa: BLE001
        t0 = Fraction(1, 2)
    ts, results, tries, nontors = [], [], 0, 0
    k = 0
    while len(ts) < nspec and tries < 3 * nspec:
        tries += 1
        tv = t0 + Fraction(k, 7) if k % 2 == 0 else t0 - Fraction(k + 1, 11)
        k += 1
        r = _spec_parts(R, s, x, t, api.rational(tv.numerator, tv.denominator), h)
        if r is None:
            if not results and tries >= 6:
                return None                               # no usable specialisation: not of this kind
            continue
        if r[0] == "undecided":
            return None
        if r[0] == "nontors":
            nontors += 1
            if nontors >= 2:
                _decide(s, x, False)
                return None
            continue
        ts.append(tv)
        results.append(r)
    if len(ts) < nspec // 2:
        return None
    if any(not r[1] for r in results):                  # no residues: nothing logarithmic to find
        return None
    if any(len(r[1]) != 1 for r in results):
        return None
    if len({r[2] for r in results}) != 1:
        return None
    parts = [r[1][0] for r in results]
    from collections import Counter
    shape = Counter((p[0].F.d, p[1]) for p in parts).most_common(1)[0][0]      # (degree of theta, order): the generic one
    parts_i = [i for i, p in enumerate(parts) if (p[0].F.d, p[1]) == shape]
    ts = [ts[i] for i in parts_i]
    parts = [parts[i] for i in parts_i]
    La, Lb = max(len(p[3]) for p in parts), max(len(p[4]) for p in parts)
    keep = [i for i, p in enumerate(parts) if len(p[3]) == La and len(p[4]) == Lb]    # special values drop a degree
    ts = [ts[i] for i in keep]
    parts = [parts[i] for i in keep]
    if len(ts) < nspec // 2:
        return None
    ns = {p[1] for p in parts}
    ds = {p[0].F.d for p in parts}
    if len(ns) != 1 or len(ds) != 1 or ds.pop() not in (1, 2):
        return None
    n = ns.pop()
    d = parts[0][0].F.d
    if d == 2 and any(p[0].psi[1] != 0 for p in parts):
        return None
    feats = []
    for C, nn, scale, a, b in parts:
        F, P = C.F, C.P
        inv = F.inv(b[-1])
        a2, b2 = P.scale(inv, a), P.scale(inv, b)
        row = {("kappa",): -C.psi[0] / (scale * n) if d == 1 else Fraction(1) / (scale * n)}
        if d == 2:
            row[("tau",)] = -C.psi[0]
        row[("la",)] = len(a2)
        row[("lb",)] = len(b2)
        for j, c in enumerate(a2):
            for i in range(d):
                row[("a", j, i)] = c[i]
        for j, c in enumerate(b2):
            for i in range(d):
                row[("b", j, i)] = c[i]
        feats.append(row)
    if len({(r[("la",)], r[("lb",)]) for r in feats}) != 1:
        return None
    fit = {}
    for key in feats[0]:
        if key in (("la",), ("lb",)):
            continue
        pq = T.rational_fit(ts, [r[key] for r in feats])
        if pq is None:
            return None
        fit[key] = _ratexpr(pq, t), pq
    la, lb = feats[0][("la",)], feats[0][("lb",)]
    zero = api._as_expr(0)
    kappa = fit[("kappa",)][0]
    y = api.sqrt(s)
    coeffs = lambda name, L, i: sum((fit[(name, j, i)][0] * x ** j for j in range(L)), zero)
    if d == 1:
        A, Bp = coeffs("a", la, 0), coeffs("b", lb, 0)
        N = lambda A, Bp: api.together(((A * api.diff(Bp, x) - api.diff(A, x) * Bp) * s + A * Bp * api.diff(s, x) / 2)
                                       / (A ** 2 - Bp ** 2 * s))
        Rc = kappa * N(A, Bp)
    else:
        tau = fit[("tau",)][0]
        th = api.symbol("wsThetaSq")
        A = coeffs("a", la, 0) + th * coeffs("a", la, 1)
        Bp = coeffs("b", lb, 0) + th * coeffs("b", lb, 1)
        num = (A * api.diff(Bp, x) - api.diff(A, x) * Bp) * s + A * Bp * api.diff(s, x) / 2
        den = A ** 2 - Bp ** 2 * s
        n0, n1 = _vreduce(api.expand(num), th, x, tau)                  # th^2 = tau: n0 + n1 th
        d0, d1 = _vreduce(api.expand(den), th, x, tau)
        # kappa * even part of th * (n0 + n1 th) / (d0 + d1 th) = kappa tau (n1 d0 - n0 d1) / (d0^2 - tau d1^2)
        Rc = kappa * tau * (n1 * d0 - n0 * d1) / (d0 ** 2 - tau * d1 ** 2)
    rem = api.cancel(api.together(R - Rc))
    try:
        Brem, Grem = E._reduce(rem, s, x, h) if rem != 0 else ({}, zero)
    except _NotElliptic:
        return None
    if Brem:
        # the logarithms remove the residues, a first/second-kind part remains for generic t: not elementary; the
        # values of t where it vanishes (the numerators of its coefficients) give the pseudo-elliptic members
        special = [api.numerator(api.together(v)) for v in Brem.values()]
        _decide(s, x, False, [n], [api.discriminant(s, x)], special)
        return None
    # the real form of the logarithm
    if d == 1:
        logs = kappa * _real_log(A, Bp, y, x, sample)
    else:
        tv0 = _value(tau, sample).real
        A0, A1, B0, B1 = (coeffs(nm, L, i) for nm, L in (("a", la), ("b", lb)) for i in (0, 1))
        A0, A1 = coeffs("a", la, 0), coeffs("a", la, 1)
        B0, B1 = coeffs("b", lb, 0), coeffs("b", lb, 1)
        if tv0 > 0:
            thv = api.sqrt(tau)
            logs = kappa * thv * _real_log(A0 + thv * A1, B0 + thv * B1, y, x, sample)
        else:
            beta = api.sqrt(-tau)
            Pp, Qp = A0 + B0 * y, beta * (A1 + B1 * y)
            par = {k: v for k, v in sample.items() if k != x}
            den = api.denominator(api.together(api.substitute(R, par)))
            qs = [_qlist(den, x)] if x in api.free_symbols(den) else []
            region = _region_bounds(api.substitute(s, par), qs, x, sample)
            arg = _continuous_arg(Pp, Qp, x, sample, region)
            if arg is None:
                return None
            logs = -kappa * beta * arg
    conds, seen = [], set()
    for c in [api.discriminant(s, x)] + [api.denominator(api.together(v[0])) for v in fit.values()]:
        c = api.factor(api.expand(c))
        if t in api.free_symbols(c) and str(c) not in seen:
            seen.add(str(c))
            conds.append(c)
    _decide(s, x, True, [n], conds)
    return const * (Grem * y + logs)


# ---------------------------------------------------------------- quartics without real roots: continuous forms

def _complex_quartic(f, x, sample):
    """int f dx for f = R(x)/sqrt(s), s a quartic without real roots, when the reduced basis part has no residues
    (alpha0 + alpha1 x + alpha2 x^2 with zero residue at infinity): an antiderivative continuous on the whole
    real line. s = lead Q1 Q2 (real positive definite quadratics); the Moebius map x = (mu + nu T)/(1 + T)
    with {mu, nu} the common harmonic pair of the roots of Q1 and Q2 makes s even in T (an affine shift when
    Q1, Q2 have the same centre), and T = sqrt(p1/q1) tan(phi) gives Legendre's form; the amplitude
    phi = atan(1/c) + atan(((c^2 + 1) x - c^2 mu - nu)/(c (nu - mu))), tan(phi) = c T, is continuous in x."""
    data = _radicand(f, x, sample)
    if data is None:
        return None
    R, s, const = data
    if api.degree(s, x) != 4:
        return None
    co = api.coefficients(s, x)
    zero = api._as_expr(0)
    try:
        num = [complex(_value(co.get(k, zero), sample)) for k in range(5)]
    except Exception:  # noqa: BLE001
        return None
    if any(abs(r.imag) < 1e-12 * max(1, abs(r)) for r in T._roots(num)):
        return None
    B, G = E._reduce(R, s, x, 4)
    a4, a3 = co[4], co.get(3, zero)
    third = any(kind not in ("one", "x", "x2") for kind in B)
    if not third:
        a0, a1, a2 = (B.get(k, zero) for k in ("one", "x", "x2"))
        I = _even_complex_quartic(a0, a1, a2, s, co, x, sample)
        if I is not None:
            return const * (G * api.sqrt(s) + I)
        third = abs(_value(a1 - a2 * a3 / (2 * a4), sample)) > 1e-25 * max(1.0, abs(_value(a1, sample)))
    if third:                                          # poles or a residue at infinity: Pi in the Weierstrass model
        I = _weierstrass_third(R, s, co, x, sample)
        return None if I is None else const * I
    cands = []
    try:
        I = _weierstrass_quartic(a0, a1, a2, s, x, sample)
        if I is not None:
            cands.append(I)
    except (_NotElliptic, ZeroDivisionError):
        pass
    quads = _real_quadratics(s, x, sample)
    if quads is not None:
        lead, (g1, f1), (g2, f2) = quads
        I = _quartic_legendre(a0, a1, a2, lead, g1, f1, g2, f2, x, sample, s)
        if I is not None:
            cands.append(I)
    cands = [I for I in cands if api.leaf_count(I) <= 4000]   # resolvent radicals can be too large
    if not cands:
        return None
    I = min(cands, key=api.leaf_count)
    return const * (G * api.sqrt(s) + I)


def _even_complex_quartic(a0, a1, a2, s, co, x, sample):
    """s = lead (y^4 + P y^2 + b^4), y = x + d, P^2 < 4 b^4 (G&R 3.165): with theta = 2 atan(y/b),
    m = (2 b^2 - P)/(4 b^2), Y = y^4 + P y^2 + b^4,
      int dy/sqrt(Y) = F(theta, m)/(2 b),  int y dy/sqrt(Y) = log(y^2 + P/2 + sqrt(Y))/2,
      int y^2 dy/sqrt(Y) = b (F(theta, m) - 2 E(theta, m))/2 + y sqrt(Y)/(y^2 + b^2),
    continuous on the real line (theta jumps only at y = oo). None when s is not of this form."""
    zero = api._as_expr(0)
    lead = co[4]
    d = api.cancel(co.get(3, zero) / (4 * lead))
    y = api.symbol("wsEvY")
    dep = api.expand(api.substitute(s, {x: y - d}) / lead)
    dc = api.coefficients(dep, y)
    if dc.get(3, zero) != 0 or dc.get(1, zero) != 0:
        return None
    P, R = dc.get(2, zero), dc.get(0, zero)
    if _value(P ** 2 - 4 * R, sample).real >= 0:
        return None
    b2 = E._psqrt(R, sample)
    b = E._psqrt(b2, sample)
    m = E._simp((2 * b2 - P) / (4 * b2))
    yx = x + d
    th = 2 * api.atan(yx / b)
    Y = api.sqrt(s) / E._psqrt(lead, sample)
    # a0 + a1 x + a2 x^2 in y = x + d
    c0 = a0 - a1 * d + a2 * d ** 2
    c1 = a1 - 2 * a2 * d
    c2 = a2
    F, Ee = api.ellipticF(th, m), api.ellipticE(th, m)
    out = api._as_expr(0)
    if c0 != 0 or c2 != 0:
        out = out + api.factor(api.together(c0 / (2 * b) + c2 * b / 2)) * F
    if c2 != 0:
        out = out - c2 * b * Ee + c2 * yx * api.sqrt(s) / (E._psqrt(lead, sample) * api.expand(yx ** 2 + b2))
    if c1 != 0:
        out = out + c1 * api.log(api.expand(yx ** 2 + P / 2) + Y) / 2
    return out / E._psqrt(lead, sample)


def _weierstrass_quartic(a0, a1, a2, s, x, sample):
    """int (a0 + a1 x + a2 x^2)/sqrt(s) dx for a quartic s without real roots, rational coefficients, leading
    coefficient lam^2 (lam rational) and zero residue at infinity: through the Weierstrass model with inf+ as
    origin, so that only the roots e1 > e2 > e3 of a cubic with rational coefficients appear (no resolvent pairing,
    no nested radicals). With s = lam^2 (x^4 + b x^3 + c x^2 + d x + e), q = x^2 + b x/2 + beta (beta = c/2 - b^2/8),
    s/lam^2 - q^2 = r1 x + r0:
        Z = sqrt(s)/lam + q,  V = (4x + b) Z + r1,  V^2 = 8 Z^3 + (b^2 - 16 beta) Z^2 + (2 b r1 - 8 r0) Z + r1^2,
        dx / sqrt(s) = (2/lam) dZ / V,  x = (V - b Z - r1)/(4 Z).
    The real points of the upper sheet form the identity component Z >= e1 (a loop through inf+); with
    m = (e2 - e3)/(e1 - e3) and the amplitude phi = pi/2 + atan(V/sqrt(8 (e1 - e3)(Z - e2)(Z - e3))) in (0, pi),
    continuous in x:
        int dZ/V = F(phi, m)/sqrt(2 (e1 - e3)),
        int Z dZ/V = (e1 F(phi, m) - (e1 - e3) E(phi, m))/sqrt(2 (e1 - e3)) + V/(4 (Z - e3)).
    None when s is not of this kind (or the cubic has one real root)."""
    zero = api._as_expr(0)
    co = api.coefficients(s, x)
    if any(api.free_symbols(v) for v in co.values()):
        return None
    a4 = co[4]
    lam = E._psqrt(a4, sample)
    if not _is_rational(lam):
        return None
    b, c, d, e = (co.get(k, zero) / a4 for k in (3, 2, 1, 0))
    if api.cancel(a1 - a2 * b / 2) != 0:
        return None
    beta = c / 2 - b ** 2 / 8
    r1, r0 = d - b * beta, e - beta ** 2
    if r1 == 0:
        return None
    Zs = api.symbol("wsWeZ")
    c2, c1, c0 = b ** 2 - 16 * beta, 2 * b * r1 - 8 * r0, r1 ** 2
    roots = _cubic_real_roots([c0 / 8, c1 / 8, c2 / 8], sample, diffs=True)
    if roots is None:
        return None
    (e1, e2, e3), dif = roots
    w = b * Zs + r1
    Cz = 8 * Zs ** 3 + c2 * Zs ** 2 + c1 * Zs + c0
    RZ = a0 - a1 * w / (4 * Zs) + a2 * (Cz + w ** 2) / (16 * Zs ** 2)
    BZ, GZ = E._reduce(api.together(RZ), api.expand(Cz), Zs, 3)
    if any(kind not in ("one", "x") for kind in BZ):
        return None
    b0, b1 = BZ.get("one", zero), BZ.get("x", zero)
    D13 = dif(0, 2)
    m = dif(1, 2) / D13
    Zx = api.sqrt(s) / lam + x ** 2 + b * x / 2 + beta
    Vx = api.expand((4 * x + b) * Zx + r1)
    Qz = (Zx - e2) * (Zx - e3)
    phi = api.pi / 2 + api.atan(Vx / api.sqrt(8 * D13 * Qz))
    F, Ee = api.ellipticF(phi, m), api.ellipticE(phi, m)
    k = api.sqrt(2 * D13)
    out = (b0 + b1 * e1) / k * F - b1 * D13 / k * Ee
    E3 = api.symbol("wsWeE3")
    Vs = (4 * x + b) * Zs + r1
    algZ = api.together(GZ * Vs + b1 * Vs / (4 * (Zs - E3)) + a2 * r1 / (8 * Zs))
    num, den = api.numerator(algZ), api.denominator(algZ)
    if Zs in api.free_symbols(num) and api.degree(api.expand(num), Zs) >= api.degree(api.expand(den), Zs):
        # the polynomial part in Z (sqrt(s) appears only in the proper fraction)
        co = api.coefficients(api.expand(num), Zs)
        algZ = api.expand(api.cancel(algZ))
    alg = api.substitute(api.substitute(algZ, {Zs: Zx}), {E3: e3})
    alt = api.substitute(GZ, {Zs: Zx}) * Vx + b1 * Vx / (4 * (Zx - e3)) + a2 * r1 / (8 * Zx)
    if api.leaf_count(alt) < api.leaf_count(alg):
        alg = alt
    return 2 / lam * (out + alg)


def _real_logs_on_loop(L, Z, e1, sample):
    """L (an antiderivative in Z of a rational function) with each log(u(Z)), u real, written log(u^2)/2 = log|u|
    unless u keeps a positive sign on the real loop Z >= e1: the logarithms are then real on the whole line."""
    from .calculus import _walk
    import numpy as np

    def positive_on_loop(u):
        try:
            co = api.coefficients(api.expand(u), Z)
            vals = [complex(_value(co.get(k, api._as_expr(0)), sample)) for k in range(max(co) + 1)]
        except Exception:  # noqa: BLE001
            return False
        if any(abs(c.imag) > 1e-12 * max(1.0, abs(c)) for c in vals):
            return False
        c = [v.real for v in vals][::-1]
        if np.polyval(c, e1 + 1.0) <= 0 or np.polyval(c, e1) < -1e-12:
            return False
        rts = np.roots(c) if len(c) > 1 else []
        return all(abs(r.imag) > 1e-9 or r.real < e1 - 1e-9 for r in rts)

    def visit(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name == "log" and Z in api.free_symbols(n.args[0]) and not positive_on_loop(n.args[0]):
            try:
                if abs(complex(_value(api.substitute(n.args[0], {Z: api.rational(int(e1) + 3, 1)}), sample)).imag) > 1e-12:
                    return n                                  # complex u: left to the caller
            except Exception:  # noqa: BLE001
                return n
            return api.log(n.args[0] ** 2) / 2
        return n
    return _walk(L, visit, {})


def _vreduce(poly, V, Z, C):
    """poly(Z, V) modulo V^2 = C(Z): (p0, p1) with poly = p0 + p1 V."""
    if V not in api.free_symbols(poly):
        return poly, api._as_expr(0)
    co = api.coefficients(api.expand(poly), V)
    p0 = p1 = api._as_expr(0)
    for k, v in co.items():
        if k % 2:
            p1 = p1 + v * C ** ((k - 1) // 2)
        else:
            p0 = p0 + v * C ** (k // 2)
    return p0, p1


def _weierstrass_third(R, s, co, x, sample):
    """int R(x)/sqrt(s) dx for a quartic s without real roots (rational coefficients, leading coefficient lam^2 with
    lam rational), R rational with real poles: through the Weierstrass model of _weierstrass_quartic, in which
        R(x) dx / sqrt(s) = (2/lam) (a(Z)/V + b(Z)) dZ   (a, b rational in Z by V^2 = C(Z)),
    b integrates by logarithms, a/V by Hermite reduction on the cubic (an algebraic part G V, F, E and, for each
    simple real pole Z0 of the reduced part, int dZ/((Z - Z0) V) = (Pi(n, phi | m) - F(phi | m)) / ((Z0 - e3) k)
    with n = (Z0 - e3)/(e1 - e3), k = sqrt(2 (e1 - e3)), the real part for n > 1 (Cauchy principal value, the pole
    on the real loop)). phi = pi/2 + atan(V/sqrt(8 (e1 - e3)(Z - e2)(Z - e3))) is continuous on the real line, so
    the antiderivative is real and continuous on every interval between the poles of R. None unless the
    cubic has three real roots and the poles have real Z0."""
    from .calculus import _int_rational
    zero = api._as_expr(0)
    if any(api.free_symbols(v) for v in co.values()) or api.free_symbols(R) - {x}:
        return None
    a4 = co[4]
    lam = E._psqrt(a4, sample)
    if False:
        return None
    b, c, d, e = (co.get(k, zero) / a4 for k in (3, 2, 1, 0))
    beta = c / 2 - b ** 2 / 8
    r1, r0 = d - b * beta, e - beta ** 2
    Zs, Vs = api.symbol("wsWeZ"), api.symbol("wsWeV")
    c2, c1, c0 = b ** 2 - 16 * beta, 2 * b * r1 - 8 * r0, r1 ** 2
    roots = _cubic_real_roots([c0 / 8, c1 / 8, c2 / 8], sample, diffs=True)
    Cz = api.expand(8 * Zs ** 3 + c2 * Zs ** 2 + c1 * Zs + c0)
    Rz = api.together(api.substitute(R, {x: (Vs - b * Zs - r1) / (4 * Zs)}))
    n0, n1 = _vreduce(api.numerator(Rz), Vs, Zs, Cz)
    d0, d1 = _vreduce(api.denominator(Rz), Vs, Zs, Cz)
    Delta = api.expand(d0 ** 2 - d1 ** 2 * Cz)
    if Delta == 0:
        return None
    a = api.cancel((n0 * d0 - n1 * d1 * Cz) / Delta)
    bb = api.cancel((n1 * d0 - n0 * d1) / Delta)
    if roots is None:                                   # one real root (a quartic with two real roots)
        Zx = api.sqrt(s) / lam + x ** 2 + b * x / 2 + beta
        Vx = api.expand((4 * x + b) * Zx + r1)
        total = _one_root_loop(a, bb, Cz, 8, Zs, Zx, Vx, sample)
        return None if total is None else 2 / lam * total
    (e1, e2, e3), dif = roots
    D13 = dif(0, 2)
    m = dif(1, 2) / D13
    k = api.sqrt(2 * D13)
    Zx = api.sqrt(s) / lam + x ** 2 + b * x / 2 + beta
    Vx = api.expand((4 * x + b) * Zx + r1)
    phi = api.acos(-Vx / ((Zx - e3) * api.sqrt(8 * (Zx - e2))))
    F, Ee = api.ellipticF(phi, m), api.ellipticE(phi, m)
    cF = cE = zero
    alg = zero
    pis = zero
    G = zero
    if a != 0:
        B, Gz = E._reduce(api.together(a), Cz, Zs, 3)
        G = Gz
        b0, b1 = B.get("one", zero), B.get("x", zero)
        cF = cF + (b0 + b1 * e1) / k
        cE = cE - b1 * D13 / k
        alg = alg + b1 * Vx / (4 * (Zx - e3))
        for kind, A in B.items():
            if kind in ("one", "x"):
                continue
            if kind[0] != "extra" or api.degree(api.expand(kind[1]), Zs) > 2:
                return None
            smp = {**sample, Zs: zero}
            for Z0, beta_j in E._partial_roots(A, kind[1], Zs, smp):
                if abs(_value(Z0, sample).imag) > 1e-30:
                    return None
                n = E._simp((Z0 - e3) / D13)
                cj = beta_j / ((Z0 - e3) * k)
                if _value(n, sample).real > 1:
                    # the pole on the real loop: Cauchy's principal value by DLMF 19.7.9,
                    # Pi(n) = F - Pi(m/n) + log|(D cos + p sin)/(D cos - p sin)|/(2 p), p = sqrt((n - 1)(1 - m/n)),
                    # with sin^2 = (e1 - e3)/(Z - e3), cos = -V/((Z - e3) sqrt(8 (Z - e2))), D^2 = (Z - e2)/(Z - e3):
                    # the logarithm is log(((V - kap (Z - e3))/(V + kap (Z - e3)))^2)/(4 p), kap = 2 p k
                    pn = api.sqrt((n - 1) * (1 - m / n))
                    kap = 2 * pn * k
                    pis = pis - cj * api.ellipticPi(E._simp(m / n), phi, m)
                    alg = alg + cj * api.log(((Vx - kap * (Zx - e3)) / (Vx + kap * (Zx - e3))) ** 2) / (4 * pn)
                else:
                    pis = pis + cj * api.ellipticPi(n, phi, m)
                    cF = cF - cj
    out = cF * F + cE * Ee + alg + pis
    total = out + api.substitute(G, {Zs: Zx}) * Vx
    if bb != 0:
        L = _int_rational(api.together(bb), Zs)
        if L is None:
            return None
        total = total + api.substitute(_real_logs_on_loop(L, Zs, _value(e1, sample).real, sample), {Zs: Zx})
    return 2 / lam * total


def _single_real_root(c2, c1, c0, sample):
    """The real root of the monic cubic Z^3 + c2 Z^2 + c1 Z + c0 (rational coefficients) when it is the only one: a
    rational root exactly, else the hyperbolic form of Cardano's formula (real, no cube roots of negative numbers);
    None with three real roots."""
    z = api.symbol("wsRootZ")
    poly = z ** 3 + c2 * z ** 2 + c1 * z + c0
    t = api.factor(poly)
    for g in (t.args if t.kind == "mul" else [t]):
        if g.kind == "pow" and g.args[1].is_number():
            g = g.args[0]
        if z in api.free_symbols(g) and api.degree(api.expand(g), z) == 1:
            cc = api.coefficients(api.expand(g), z)
            return api.cancel(-cc.get(0, api._as_expr(0)) / cc[1])
    sh = c2 / 3
    P = api.cancel(c1 - c2 ** 2 / 3)
    Q = api.cancel(2 * c2 ** 3 / 27 - c2 * c1 / 3 + c0)
    disc = _value(Q ** 2 / 4 + P ** 3 / 27, sample).real
    if disc <= 0:
        return None
    Pv, Qv = _value(P, sample).real, _value(Q, sample).real
    if Pv < 0:
        sg = 1 if Qv > 0 else -1
        aq = api.sqrt(-3 / P) * 3 * (Q if sg > 0 else -Q) / (-2 * P)
        t0 = -2 * sg * api.sqrt(-P / 3) * api.cosh(api.acosh(aq) / 3)
    elif Pv > 0:
        t0 = -2 * api.sqrt(P / 3) * api.sinh(api.asinh(3 * Q / (2 * P) * api.sqrt(3 / P)) / 3)
    else:
        return None
    return t0 - sh


def _one_root_loop(a, bb, Cz, kap0, Zs, Zx, Vx, sample):
    """int (a(Z)/V + bb(Z)) dZ on the real loop of V^2 = Cz(Z) = kap0 (Z - e1)((Z - p)^2 + q^2) (one real root e1),
    as a function of x through Z = Zx, V = Vx. With u = Z - e1, d = e1 - p, A^2 = d^2 + q^2 = C'(e1)/kap0 and
    tan(phi/2) = V/sqrt(kap0 A g), g = u^2 + 2 d u + A^2 (phi in (-pi, pi), continuous in x):
        int dZ/V = F(phi|m)/K,   m = (A - d)/(2 A),   K = sqrt(kap0 A);
        int u dZ/V = (A F - 2 A E)/K + 2 V/(kap0 (A + u));
        int dZ/((Z - Z0) V) = (-F/alpha + (1 + alpha)/alpha J)/(K (A - u0)),  u0 = Z0 - e1, alpha = (A + u0)/(A - u0),
        J = Pi(n|phi, m)/(1 - alpha^2) + (alpha/a_) * (atan(mu w)/mu or log((1 + lam w)^2/(1 - lam w)^2)/(4 lam)),
        n = alpha^2/(alpha^2 - 1), a_ = 1 - alpha^2, c_ = m + alpha^2 (1 - m), w = 2 sqrt(A) V/(sqrt(kap0) g)
    (the pole on the loop, n > 1: Cauchy's principal value by DLMF 19.7.9). Reduction by Hermite on the cubic
    (an algebraic part G V). None for poles with complex Z0 or of order > 1 after the reduction."""
    from .calculus import _int_rational
    zero = api._as_expr(0)
    co3 = api.coefficients(api.expand(Cz), Zs)
    c2, c1, c0 = (co3.get(k, zero) / kap0 for k in (2, 1, 0))
    e1 = _single_real_root(c2, c1, c0, sample)
    if e1 is None:
        return None
    Aq = E._simp(3 * e1 ** 2 + 2 * c2 * e1 + c1)
    if _value(Aq, sample).real <= 0:
        return None
    A = api.sqrt(Aq)
    d = (3 * e1 + c2) / 2
    m = (A - d) / (2 * A)
    K = api.sqrt(kap0 * A)
    u = Zx - e1
    g = u ** 2 + 2 * d * u + Aq
    phi = 2 * api.atan(Vx / api.sqrt(kap0 * A * g))
    F, Ee = api.ellipticF(phi, m), api.ellipticE(phi, m)
    cF = cE = zero
    alg = zero
    pis = zero
    G = zero
    if a != 0:
        B, Gz = E._reduce(api.together(a), Cz, Zs, 3)
        G = Gz
        b0, b1 = B.get("one", zero), B.get("x", zero)
        cF = cF + (b0 + b1 * e1 + b1 * A) / K
        cE = cE - 2 * b1 * A / K
        alg = alg + 2 * b1 * Vx / (kap0 * (A + u))
        w = 2 * api.sqrt(A) * Vx / (api.sqrt(kap0) * g)
        for kind, Anum in B.items():
            if kind in ("one", "x"):
                continue
            if kind[0] != "extra" or api.degree(api.expand(kind[1]), Zs) > 2:
                return None
            smp = {**sample, Zs: zero}
            for Z0, beta_j in E._partial_roots(Anum, kind[1], Zs, smp):
                cplx = abs(_value(Z0, sample).imag) > 1e-30       # a pole outside the real domain: conjugate pair
                u0 = Z0 - e1
                if abs(_value(A - u0, sample)) < 1e-12 or abs(_value(u0, sample)) < 1e-12:
                    return None
                al = (A + u0) / (A - u0) if cplx else E._simp((A + u0) / (A - u0))
                al2 = al ** 2
                aa = 1 - al2
                cc = m + al2 * (1 - m)
                n = al2 / (al2 - 1)
                cj = beta_j / (K * (A - u0))
                # J = Pi(n)/(1 - al^2) + Jodd
                if cplx:
                    mu = api.sqrt(cc / aa)
                    PiExpr = api.ellipticPi(n, phi, m)
                    pv_alg = zero
                    Jodd = al / (aa * mu) * api.atan(mu * w)
                    f1 = (1 + al) / al / aa
                    pis = pis + cj * f1 * PiExpr
                    alg = alg + cj * (1 + al) / al * Jodd
                    cF = cF - cj / al
                    continue
                if _value(al2, sample).real > 1:
                    pn = api.sqrt((n - 1) * (1 - m / n))
                    sn = 2 * api.sqrt(A) * Vx / ((A + u) * api.sqrt(kap0 * g))
                    num = g * (A - u) + 2 * pn * api.sqrt(A) * (A + u) * Vx / api.sqrt(kap0)
                    den = g * (A - u) - 2 * pn * api.sqrt(A) * (A + u) * Vx / api.sqrt(kap0)
                    PiExpr = F - api.ellipticPi(E._simp(m / n), phi, m)
                    pv_alg = api.log(num ** 2 / den ** 2) / (4 * pn)
                else:
                    PiExpr = api.ellipticPi(n, phi, m)
                    pv_alg = zero
                ac = _value(aa * cc, sample).real
                if ac > 0:
                    mu = api.sqrt(E._simp(cc / aa))
                    Jodd = al / (aa * mu) * api.atan(mu * w)
                elif ac < 0:
                    lam_ = api.sqrt(E._simp(-cc / aa))
                    Jodd = al / (aa * lam_) * api.log(((1 + lam_ * w) / (1 - lam_ * w)) ** 2) / 4
                else:
                    return None
                # (1 + al)/al * (Pi/(1 - al^2) + pv_alg/(1 - al^2) + Jodd) - F/al
                f1 = (1 + al) / al / aa
                pis = pis + cj * f1 * PiExpr
                alg = alg + cj * (f1 * pv_alg + (1 + al) / al * Jodd)
                cF = cF - cj / al
    out = cF * F + cE * Ee + alg + pis
    total = out + api.substitute(G, {Zs: Zx}) * Vx
    if bb != 0:
        L = _int_rational(api.together(bb), Zs)
        if L is None:
            return None
        total = total + api.substitute(_real_logs_on_loop(L, Zs, _value(e1, sample).real, sample), {Zs: Zx})
    return total


def _third_kind_one_root(f, x, sample, require_third=True):
    """A third-kind integral R(x)/sqrt(s) (real poles, or a residue at infinity of a quartic) whose real curve has one
    real component with a complex pair of roots (a cubic with one real root, a quartic with two real roots): the
    Weierstrass loop with one real root, real and continuous on the whole domain (the Carlson forms with complex
    arguments of the generic route hold near their base point only). None when not of this kind."""
    import numpy as np
    data = _radicand(f, x, sample)
    if data is None:
        return None
    R, s, const = data
    h = api.degree(s, x)
    if h not in (3, 4) or api.free_symbols(R) - {x} or api.free_symbols(s) - {x}:
        return None
    co = api.coefficients(s, x)
    zero = api._as_expr(0)
    try:
        num = [float(_value(co.get(k, zero), sample).real) for k in range(h, -1, -1)]
    except Exception:  # noqa: BLE001
        return None
    nreal = sum(1 for r in np.roots(num) if abs(r.imag) < 1e-9 * max(1.0, abs(r)))
    if (h == 3 and nreal != 1) or (h == 4 and nreal != 2):
        return None
    B, G = E._reduce(R, s, x, h)
    third = any(kind not in ("one", "x", "x2") for kind in B)
    if h == 4 and not third:
        a4, a3 = co[4], co.get(3, zero)
        third = abs(_value(B.get("x", zero) - B.get("x2", zero) * a3 / (2 * a4), sample)) > 1e-25
    if not third and require_third:
        return None
    if h == 3:
        I = _third_cubic(R, s, co, x, sample)
    else:
        I = _quartic_via_root(R, s, x, sample)
        if I is None and _value(co[4], sample).real > 0:
            I = _weierstrass_third(R, s, co, x, sample)
    if I is None:
        return None
    I = const * I
    if not _verified_on_domain(f, I, x, s, R, sample):
        return None
    return I


def _verified_on_domain(f, F, x, s, R, sample, tol=1e-9):
    """F is an antiderivative of f on every interval of the real domain (s > 0, between the real roots of s and the
    real poles of R): certified quadrature between grid points of each interval, F real. The closed forms with
    complex parameters (a pole outside the domain) are accepted only when this holds."""
    import numpy as np
    from fractions import Fraction
    from .integration import integrate_numeric
    zero = api._as_expr(0)
    par = {k: v for k, v in sample.items() if k != x}
    if par:
        return True
    try:
        co = api.coefficients(api.expand(s), x)
        rts = [r.real for r in np.roots([float(_value(co.get(k, zero), sample).real) for k in range(max(co), -1, -1)])
               if abs(r.imag) < 1e-9 * max(1.0, abs(r))]
        den = api.denominator(api.together(R))
        if x in api.free_symbols(den):
            dc = api.coefficients(api.expand(den), x)
            rts += [r.real for r in np.roots([float(_value(dc.get(k, zero), sample).real) for k in range(max(dc), -1, -1)])
                    if abs(r.imag) < 1e-9 * max(1.0, abs(r))]
        pts = sorted(set(rts))
        bounds = [-np.inf] + pts + [np.inf]
        sv = lambda t: float(_value(api.substitute(s, {x: api.rational(*_float_fraction(t))}), {}).real)
        nchecked = 0
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            if np.isinf(lo) and np.isinf(hi):
                cand = [-30.0, -6.0, -1.5, 0.0, 1.5, 6.0, 30.0]
            elif np.isinf(lo):
                cand = [hi - 30.0, hi - 6.0, hi - 2.0, hi - 0.6, hi - 0.05]
            elif np.isinf(hi):
                cand = [lo + 0.05, lo + 0.6, lo + 2.0, lo + 6.0, lo + 30.0]
            else:
                cand = [lo + (hi - lo) * f_ for f_ in (0.05, 0.3, 0.5, 0.7, 0.95)]
            mid = cand[len(cand) // 2]
            if sv(mid) <= 0:
                continue
            cand = sorted({Fraction(c).limit_denominator(1 << 12) + Fraction(1, 1009) for c in cand})
            cand = [c for c in cand if (lo < float(c) < hi)]          # off the integers: removable singularities of F
            if len(cand) < 2:
                continue
            vals = [complex(api.evaluate(api.substitute(F, {x: api.rational(c.numerator, c.denominator)}),
                                         backend="arb", digits=15)) for c in cand]
            if any(abs(v.imag) > 1e-8 * max(1.0, abs(v)) for v in vals):
                return False
            for k in range(len(cand) - 1):
                a_, b_ = cand[k], cand[k + 1]
                q = complex(integrate_numeric(f, x, api.rational(a_.numerator, a_.denominator),
                                              api.rational(b_.numerator, b_.denominator), 15))
                if abs(vals[k + 1] - vals[k] - q) > tol * max(1.0, abs(q)):
                    return False
                nchecked += 1
        return nchecked > 0
    except Exception:  # noqa: BLE001
        return False


def _quartic_via_root(R, s, x, sample):
    """A quartic with a rational real root r: u = 1/(x - r) makes sqrt(s(x)) = sqrt(s~(u))/u^2 with s~(u) = u^4 s(r + 1/u) a
    cubic, and R(x) dx/sqrt(s) = -R(r + 1/u) du/sqrt(s~): the cubic route (a negative leading coefficient of the
    quartic included). The base point u = 1/(x - r) maps the domain next to r onto the cubic's [e1, oo)."""
    zero = api._as_expr(0)
    fl = api.factor(s)
    roots = []
    for g in (fl.args if fl.kind == "mul" else [fl]):
        if g.kind == "pow" and g.args[1].is_number():
            g = g.args[0]
        if x in api.free_symbols(g) and api.degree(api.expand(g), x) == 1:
            cc = api.coefficients(api.expand(g), x)
            roots.append(api.cancel(-cc.get(0, zero) / cc[1]))
    xv = _value(sample[x], sample).real
    for r in roots:
        rv = _value(r, sample).real
        if abs(xv - rv) < 1e-12:
            continue
        u = api.symbol("wsRootU")
        st = api.expand(api.cancel(api.substitute(s, {x: r + 1 / u}) * u ** 4))
        if api.degree(st, u) != 3:
            continue
        Rt = api.cancel(api.together(-api.substitute(R, {x: r + 1 / u})))
        smp = {**{k: v for k, v in sample.items() if k != x}, u: 1 / (sample[x] - r)}
        if _value(st, smp).real <= 0:
            continue
        G = _third_cubic(Rt, st, api.coefficients(st, u), u, smp)
        if G is not None:
            return api.substitute(G, {u: 1 / (x - r)})
    return None


def _third_cubic(R, s, co, x, sample):
    """int R(x)/sqrt(s) dx for a cubic with one real root (rational coefficients), R rational with real poles: Z = a3 x,
    V = a3 sqrt(s) on V^2 = Z^3 + b Z^2 + a3 c Z + a3^2 d, R(x) dx/sqrt(s) = R(Z/a3) dZ/V; the loop Z >= e1 (the
    domain x >= r) with the continuous amplitude of _one_root_loop. A negative leading coefficient by x -> -x."""
    zero = api._as_expr(0)
    if any(api.free_symbols(v) for v in co.values()) or api.free_symbols(R) - {x}:
        return None
    a3 = co[3]
    if _value(a3, sample).real < 0:
        t = api.symbol("wsCubT")
        s2 = api.expand(api.substitute(s, {x: -t}))
        G = _third_cubic(api.substitute(R, {x: -t}), s2, api.coefficients(s2, t), t,
                         {**{k: v for k, v in sample.items() if k != x}, t: -sample[x]})
        return None if G is None else -api.substitute(G, {t: -x})
    if _value(a3, sample).real <= 0:
        return None
    b, c, d = co.get(2, zero), co.get(1, zero), co.get(0, zero)
    Zs = api.symbol("wsWeZ")
    Cz = api.expand(Zs ** 3 + b * Zs ** 2 + a3 * c * Zs + a3 ** 2 * d)
    if _cubic_real_roots([a3 ** 2 * d, a3 * c, b], sample) is not None:
        return None                                      # three real roots: the Carlson route
    a = api.cancel(api.together(api.substitute(R, {x: Zs / a3})))
    Zx, Vx = a3 * x, a3 * api.sqrt(s)
    return _one_root_loop(a, zero, Cz, 1, Zs, Zx, Vx, sample)


def _cubic_real_roots(c, sample, diffs=False):
    """The three real roots e1 > e2 > e3 of c0 + c1 z + c2 z^2 + z^3 (rational coefficients) in radicals (rational
    roots exactly, else the trigonometric form), or None with one real root. diffs: also a function giving
    e_i - e_j compactly (-sqrt(3) rho sin(psi - pi (k_i + k_j)/3) sgn(k_j - k_i) in the trigonometric form)."""
    z = api.symbol("wsCubZ")
    poly = _qpoly(list(c) + [api._as_expr(1)], z)
    t = api.factor(poly)
    rat, rest = [], []
    for g in (t.args if t.kind == "mul" else [t]):
        e = 1
        if g.kind == "pow" and g.args[1].is_number():
            g, e = g.args[0], int(g.args[1].to_python())
        if z not in api.free_symbols(g):
            continue
        co = api.coefficients(api.expand(g), z)
        if max(co) == 1:
            rat.extend([api.cancel(-co.get(0, api._as_expr(0)) / co[1])] * e)
        else:
            rest.append((g, co))
    zero = api._as_expr(0)
    if len(rat) == 3:
        roots = rat
    elif len(rat) == 1:
        g, co = rest[0]
        A, B, C = co[2], co.get(1, zero), co.get(0, zero)
        disc = B ** 2 - 4 * A * C
        if _value(disc, sample).real <= 0:
            return None
        sd = api.sqrt(disc)
        roots = rat + [(-B + sd) / (2 * A), (-B - sd) / (2 * A)]
    else:
        c0, c1, c2 = c
        sh = c2 / 3
        P = api.cancel(c1 - c2 ** 2 / 3)
        Q = api.cancel(2 * c2 ** 3 / 27 - c2 * c1 / 3 + c0)
        if _value(Q ** 2 / 4 + P ** 3 / 27, sample).real >= 0:
            return None
        rho = 2 * api.sqrt(-P / 3)
        ang = api.acos(3 * Q / (2 * P) * api.sqrt(-3 / P)) / 3
        roots = [(rho * api.cos(ang - 2 * k * api.pi / 3) - sh, k) for k in range(3)]
        roots.sort(key=lambda r: -_value(r[0], sample).real)
        ks = [k for r, k in roots]

        def dif(i, j):
            ki, kj = ks[i], ks[j]
            # cos A - cos B = -2 sin((A + B)/2) sin((A - B)/2); sin(pi n/3) = +-sqrt(3)/2
            sgn = 1 if kj > ki else -1
            return -sgn * api.sqrt(3) * rho * api.sin(ang - (ki + kj) * api.pi / 3)
        out = [r for r, k in roots]
        return (out, dif) if diffs else out
    roots.sort(key=lambda r: -_value(r, sample).real)
    if diffs:
        return roots, (lambda i, j: E._simp(roots[i] - roots[j]))
    return roots


def _radicand(f, x, sample):
    """f = const * R(x) / sqrt(s), s squarefree, positive at the sample: (R, s, const) (parameters allowed)."""
    R, bases = E._split(f, x)
    const = api._as_expr(1)
    s = api._as_expr(1)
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
            gv = _value(g, sample)
            if abs(gv.imag) > 1e-30 or gv.real == 0:
                return None
            sig = 1 if gv.real > 0 else -1
            gg = api.expand(sig * g)
            E._register(gg)
            k = k * api._as_expr(sig) ** m
            R = R * gg ** ((1 - m) // 2 if m % 2 else -m // 2)
            if m % 2:
                s = s * gg
        kv = _value(k, sample)
        const = const / (api.sqrt(k) if kv.real > 0 else api.I * api.sqrt(-k))
    return api.together(R), api.expand(s), const


def _real_quadratics(s, x, sample):
    """s = lead (x^2 + g1 x + f1)(x^2 + g2 x + f2), real quadratics with negative discriminants: (lead, (g1, f1),
    (g2, f2)), or None. From the factorisation over Q(parameters), an even quartic, or (rational coefficients)
    the resolvent cubic in radicals."""
    zero = api._as_expr(0)
    t = api.factor(s)
    lead = api._as_expr(1)
    qs = []
    for g in (t.args if t.kind == "mul" else [t]):
        m = 1
        if g.kind == "pow" and g.args[1].is_number():
            g, m = g.args[0], int(g.args[1].to_python())
        if x not in api.free_symbols(g):
            lead = lead * g ** m
            continue
        co = api.coefficients(api.expand(g), x)
        lc = co[max(co)]
        lead = lead * lc ** m
        qs.extend([[co.get(k, zero) / lc for k in range(max(co) + 1)]] * m)
    if len(qs) == 2 and all(len(q) == 3 for q in qs):
        return lead, (qs[0][1], qs[0][0]), (qs[1][1], qs[1][0])
    if len(qs) != 1 or len(qs[0]) != 5:
        return None
    c = qs[0]                                          # monic quartic
    if c[3] == 0 and c[1] == 0:                        # x^4 + p x^2 + q
        p, q = c[2], c[0]
        disc = p ** 2 - 4 * q
        if _value(disc, sample).real >= 0:
            r = E._psqrt(disc, sample)
            return lead, (zero, (p + r) / 2), (zero, (p - r) / 2)
        be = E._psqrt(q, sample)
        al = E._psqrt(2 * be - p, sample)
        return lead, (al, be), (-al, be)
    if any(api.free_symbols(v) for v in c):
        return None
    # depressed y^4 + P y^2 + Qy + Rr, x = y - c3/4; resolvent A^3 + 2P A^2 + (P^2 - 4 Rr) A - Q^2 = 0, A = alpha^2
    d = c[3] / 4
    y = api.symbol("wsResY")
    dep = api.expand(api.substitute(_qpoly(c, x), {x: y - d}))
    dc = api.coefficients(dep, y)
    P, Qc, Rr = dc.get(2, zero), dc.get(1, zero), dc.get(0, zero)
    if Qc == 0:                                        # even in y = x + d
        disc = P ** 2 - 4 * Rr
        if _value(disc, sample).real >= 0:
            r = E._psqrt(disc, sample)
            return lead, (2 * d, d ** 2 + (P + r) / 2), (2 * d, d ** 2 + (P - r) / 2)
        be = E._psqrt(Rr, sample)
        al = E._psqrt(2 * be - P, sample)
        return lead, (2 * d + al, d ** 2 + al * d + be), (2 * d - al, d ** 2 - al * d + be)
    A = _positive_cubic_root([-(Qc ** 2), P ** 2 - 4 * Rr, 2 * P, api._as_expr(1)], sample)
    if A is None:
        return None
    al = api.sqrt(A)
    be = (P + A - Qc / al) / 2
    ga = (P + A + Qc / al) / 2
    # y^2 + al y + be with y = x + d: x^2 + (2 d + al) x + d^2 + al d + be
    return lead, (2 * d + al, d ** 2 + al * d + be), (2 * d - al, d ** 2 - al * d + ga)


def _qpoly(c, x):
    return sum((v * x ** k for k, v in enumerate(c)), api._as_expr(0))


def _positive_cubic_root(c, sample):
    """A positive real root of c0 + c1 z + c2 z^2 + z^3 (numerical coefficients) in radicals (Cardano, or the
    trigonometric form for three real roots); a rational root when there is one."""
    z = api.symbol("wsCubZ")
    poly = _qpoly(c, z)
    t = api.factor(poly)
    for g in (t.args if t.kind == "mul" else [t]):
        if g.kind == "pow":
            g = g.args[0]
        co = api.coefficients(api.expand(g), z) if z in api.free_symbols(g) else {}
        if co and max(co) == 1:
            r = api.cancel(-co.get(0, api._as_expr(0)) / co[1])
            if _value(r, sample).real > 0:
                return r
    c0, c1, c2 = c[0], c[1], c[2]
    sh = c2 / 3                                        # z = w - c2/3: w^3 + Pw + Q
    P = api.cancel(c1 - c2 ** 2 / 3)
    Q = api.cancel(2 * c2 ** 3 / 27 - c2 * c1 / 3 + c0)
    D = api.cancel(Q ** 2 / 4 + P ** 3 / 27)
    Dv = _value(D, sample).real
    cands = []
    if Dv < 0:                                         # three real roots
        rho = 2 * api.sqrt(-P / 3)
        ang = api.acos(3 * Q / (2 * P) * api.sqrt(-3 / P)) / 3
        for k in range(3):
            cands.append(rho * api.cos(ang - 2 * k * api.pi / 3) - sh)
    else:
        sd = api.sqrt(D)
        def cbrt(e):
            v = _value(e, sample).real
            return e ** api.rational(1, 3) if v >= 0 else -((-e) ** api.rational(1, 3))
        cands.append(cbrt(-Q / 2 + sd) + cbrt(-Q / 2 - sd) - sh)
    best = None
    for r in cands:
        v = _value(r, sample).real
        if v > 0 and (best is None or v > best[0]):
            best = (v, r)
    return None if best is None else best[1]


def _quartic_legendre(a0, a1, a2, lead, g1, f1, g2, f2, x, sample, s):
    """int (a0 + a1 x + a2 x^2) / sqrt(s) dx, s = lead Q1 Q2 (zero residue at infinity), continuous on the real
    line. The reduction in T and the algebraic part are computed with symbols for mu, nu, Q_i(mu), Q_i(nu) and
    the coefficients of Q1 (their relations are not needed: the integrand in T is valid for independent values);
    the algebraic part, regular at x = nu, is divided by (nu - x)^j formally; the values are substituted last."""
    zero = api._as_expr(0)
    Tt = api.symbol("wsQuaT")
    Mu, Nu, P1, Q1, P2, Q2, G1, F1 = (api.symbol(n) for n in ("wsQuaMu", "wsQuaNu", "wsQuaP1", "wsQuaQ1",
                                                            "wsQuaP2", "wsQuaQ2", "wsQuaG1", "wsQuaF1"))
    same = abs(_value(g1 - g2, sample)) < 1e-25
    if same:                                           # x = T - g/2, Q_i = T^2 + p_i
        mu = nu = None
        p1, q1 = api.cancel(f1 - g1 ** 2 / 4), api._as_expr(1)
        p2, q2 = api.cancel(f2 - g2 ** 2 / 4), api._as_expr(1)
        lab = [(g1, f1), (g2, f2)]
    else:
        sig = api.cancel(2 * (f2 - f1) / (g1 - g2))
        pi_ = api.cancel(-f1 - g1 * sig / 2)
        rd = E._psqrt(api.cancel(sig ** 2 - 4 * pi_), sample)
        mu, nu = (sig - rd) / 2, (sig + rd) / 2
        Qa = lambda gg, ff, v: v ** 2 + gg * v + ff
        p1, q1 = Qa(g1, f1, mu), Qa(g1, f1, nu)
        p2, q2 = Qa(g2, f2, mu), Qa(g2, f2, nu)
        lab = [(g1, f1), (g2, f2)]
    if _value(q2 * p1 / (q1 * p2), sample).real > 1:   # labels with 0 <= m = 1 - q2 p1 / (q1 p2) < 1
        p1, p2, q1, q2 = p2, p1, q2, q1
        lab = lab[::-1]
    vals = {P1: p1, Q1: q1, P2: p2, Q2: q2, G1: lab[0][0], F1: lab[0][1]}
    if same:
        RT = a0 + a1 * (Tt - G1 / 2) + a2 * (Tt - G1 / 2) ** 2
    else:
        vals.update({Mu: mu, Nu: nu})
        xT = (Mu + Nu * Tt) / (1 + Tt)
        RT = (Nu - Mu) * (a0 + a1 * xT + a2 * xT ** 2)
    PT = (P1 + Q1 * Tt ** 2) * (P2 + Q2 * Tt ** 2)
    BT, GT = E._reduce(api.together(RT), api.expand(PT), Tt, 4)
    out = {}
    for kind, coef in BT.items():
        try:
            val = _value(api.substitute(coef, vals), sample)
        except Exception:  # noqa: BLE001
            return None
        if abs(val) < 1e-22:
            continue
        if kind not in ("one", "x2"):
            return None                                # a T term or a pole at T = -1: a residue
        out[kind] = coef
    # transcendental part: int dT/sqrt(P) = k1 F(phi, m); int T^2 dT/sqrt(P) = (p1/q1) k1 (Delta tan(phi) - E)/(1 - m)
    # with Delta tan(phi) = sqrt(q1/p2) T sqrt(P)/(p1 + q1 T^2); (p1/q1) k1 sqrt(q1/p2)/(1 - m) = 1/q2
    algT = GT
    if "x2" in out:
        algT = algT + out["x2"] / Q2 * Tt / (P1 + Q1 * Tt ** 2)
    Q1x = x ** 2 + G1 * x + F1
    if same:
        algx = api.together(api.substitute(algT, {Tt: x + G1 / 2}))
    else:
        # sqrt(P) = sqrt(s/lead) (1 + T)^2; T/(p1 + q1 T^2) (1 + T)^2 = T / Q1(x)
        algx = api.substitute(GT, {Tt: (x - Mu) / (Nu - x)}) * (Nu - Mu) ** 2 / (Nu - x) ** 2
        if "x2" in out:
            algx = algx + out["x2"] / Q2 * (x - Mu) / ((Nu - x) * Q1x)
        algx = api.together(algx)
        num, den = api.numerator(algx), api.factor(api.denominator(algx))
        # the algebraic part is regular at x = nu: divide the numerator by the powers of (nu - x) formally
        j, rest = 0, api._as_expr(1)
        for g in (den.args if den.kind == "mul" else [den]):
            e = 1
            if g.kind == "pow" and g.args[1].is_number():
                g, e = g.args[0], int(g.args[1].to_python())
            if api.expand(g - (Nu - x)) == 0 or api.expand(g + (Nu - x)) == 0:
                j += e
                rest = rest * (g / (Nu - x)) ** e
            else:
                rest = rest * g ** e
        if j:
            quo, rem = _synthetic(api.expand(num), x, Nu, j)
            if abs(_value(api.substitute(api.substitute(rem, vals), {x: sample[x]}), sample)) > 1e-18:
                return None
            algx = quo / rest
    m = 1 - q2 * p1 / (q1 * p2)
    m = _simp_num(m, sample) if not api.free_symbols(m) - set(sample) or True else m
    cc = E._psqrt(api.cancel(q1 / p1), sample)
    k1 = 1 / E._psqrt(api.cancel(q1 * p2), sample)
    if same:
        phi = api.atan(cc * (x + lab[0][0] / 2))
    else:
        phi = api.atan(1 / cc) + api.atan(((cc ** 2 + 1) * x - cc ** 2 * mu - nu) / (cc * (nu - mu)))
    res = api._as_expr(0)
    if "one" in out:
        res = res + api.substitute(out["one"], vals) * k1 * api.ellipticF(phi, m)
    if "x2" in out:
        res = res - api.substitute(out["x2"], vals) * p1 / q1 * k1 / (1 - m) * api.ellipticE(phi, m)
    sl = E._psqrt(lead, sample)
    alg = api.substitute(algx, vals)
    return res / sl + alg / lead * api.sqrt(s)


def _synthetic(p, x, c, j):
    """p(x) / (c - x)^j as (quotient, remainder) by formal division (c a symbol)."""
    co = api.coefficients(p, x)
    n = max(co)
    a = [co.get(k, api._as_expr(0)) for k in range(n + 1)]
    for _ in range(j):                                  # divide by (x - c), then flip the sign
        if len(a) <= 1:
            return api._as_expr(0), sum((v * x ** k for k, v in enumerate(a)), api._as_expr(0))
        q = [api._as_expr(0)] * (len(a) - 1)
        acc = a[-1]
        q[-1] = acc
        for k in range(len(a) - 2, 0, -1):
            acc = a[k] + c * acc
            q[k - 1] = acc
        rem = a[0] + c * acc
        a = [-v for v in q]
    quo = sum((v * x ** k for k, v in enumerate(a)), api._as_expr(0))
    return quo, rem


def _simp_num(e, sample):
    try:
        return E._simp(e)
    except Exception:  # noqa: BLE001
        return e


def _region_bounds(s, qs, x, sample):
    """(lo, hi): the nearest real roots of s and of the poles q around the sample value of x (floats)."""
    xv = _value(sample[x], sample).real
    pts = []
    for p in [_qlist(s, x)] + list(qs):
        for r in T._roots(p):
            if abs(r.imag) < 1e-9 * max(1, abs(r)):
                pts.append(r.real)
    lo = max([p for p in pts if p < xv - 1e-12], default=float("-inf"))
    hi = min([p for p in pts if p > xv + 1e-12], default=float("inf"))
    return lo, hi


def _kexpr(F, c, theta):
    """An element of K = Q(theta) as an expression, theta an expression."""
    return sum((api.rational(v.numerator, v.denominator) * theta ** k for k, v in enumerate(c) if v), api._as_expr(0))


def _kpoly(F, a, theta, x):
    return sum((_kexpr(F, c, theta) * x ** k for k, c in enumerate(a)), api._as_expr(0))


def _even_odd(F, a):
    """a in K[x], K = Q(theta) with theta^2 = tau: (even, odd) parts as polynomials over Q(tau) (lists of
    lists: coefficient k of x is a polynomial in tau)."""
    ev, od = [], []
    for c in a:
        ev.append([c[i] for i in range(0, F.d, 2)])
        od.append([c[i] for i in range(1, F.d, 2)])
    return ev, od


def _taupoly(p, tau, x):
    return sum((sum((api.rational(v.numerator, v.denominator) * tau ** j for j, v in enumerate(c) if v), api._as_expr(0))
                * x ** k for k, c in enumerate(p)), api._as_expr(0))


def _normalise_ab(C, a, b):
    """(a, b) scaled by an element of K: b monic, then rational denominators cleared."""
    F, P = C.F, C.P
    from fractions import Fraction
    from math import gcd
    c = F.inv(b[-1])
    a, b = P.scale(c, a), P.scale(c, b)
    den, num = 1, 0
    for e in a + b:
        for v in e:
            den = den * v.denominator // gcd(den, v.denominator)
    for e in a + b:
        for v in e:
            num = gcd(num, abs((v * den).numerator))
    k = F.el(Fraction(den, num or 1))
    return P.scale(k, a), P.scale(k, b)


def _log_terms(C, n, scale, a, b, sl, s, x, sample, region):
    """The real form of sum over the conjugate classes of (theta / scale) (1 / n) log f, f = (a + b y) / U:
    (theta / (2 scale n)) log((a + b y) / (a - b y)) for real theta, -(beta / (scale n)) arg(a + b y) for
    theta = i beta (an atan with no jump on the region). None when the residue field is not supported."""
    from fractions import Fraction
    F = C.F
    a, b = _normalise_ab(C, a, b)
    y = api.sqrt(s)
    out = api._as_expr(0)
    if F.d == 1:
        th = api.rational(F.gen()[0].numerator, F.gen()[0].denominator)
        A, Bp = _kpoly(F, a, api._as_expr(0), x), _kpoly(F, b, api._as_expr(0), x)
        return th / (scale * n) * _real_log(A, Bp, y, x, sample)
    if not T._even(C.psi) or len(C.psi) > 5:
        return _log_rootsum(C, n, scale, a, b, s, x)
    # theta^2 = tau, tau a root of phi(Z) = psi(sqrt(Z)) (degree 1 or 2)
    phi = [C.psi[k] for k in range(0, len(C.psi), 2)]
    taus = []
    if len(phi) == 2:
        taus.append(api.rational((-phi[0]).numerator, (-phi[0]).denominator))
    elif len(phi) == 3:
        p0, p1 = phi[0] / phi[2], phi[1] / phi[2]
        disc = p1 * p1 - 4 * p0
        if disc < 0:
            return None
        rq = lambda v: api.rational(v.numerator, v.denominator)
        for sg in (1, -1):
            taus.append(rq(-p1 / 2) + sg * api.sqrt(rq(disc)) / 2)
    else:
        return None
    ev_a, od_a = _even_odd(F, a)
    ev_b, od_b = _even_odd(F, b)
    for tau in taus:
        tv = _value(tau, {}).real
        A0, A1 = _taupoly(ev_a, tau, x), _taupoly(od_a, tau, x)
        B0, B1 = _taupoly(ev_b, tau, x), _taupoly(od_b, tau, x)
        if tv > 0:
            th = api.sqrt(tau)
            out = out + th / (scale * n) * _real_log(A0 + th * A1, B0 + th * B1, y, x, sample)
        else:
            beta = api.sqrt(-tau)
            P = A0 + B0 * y
            Qp = beta * (A1 + B1 * y)
            arg = _continuous_arg(P, Qp, x, sample, region)
            if arg is None:
                return None
            out = out - beta / (scale * n) * arg
    return out


def _log_rootsum(C, n, scale, a, b, s, x):
    """The logarithmic part of a class whose residue field is beyond the real forms of _log_terms (psi not even, or
    of degree > 4): rootSum(psi(t), (t / (2 scale n)) h log((a_t + b_t y)/(a_t - b_t y)), t) with a_t, b_t the
    polynomials of the class function with the generator replaced by t and h = 1/2 for an even psi (its roots come
    in pairs +-theta with the same term). Exact derivative (the roots move with nothing: x-free polynomial), valid on
    the interval around the sample where no logarithm of the sum crosses its branch cut."""
    from .rootsum import root_sum
    t = api.symbol("wsRsT")
    F = C.F
    y = api.sqrt(s)
    A, Bp = _kpoly(F, a, t, x), _kpoly(F, b, t, x)
    half = api.rational(1, 2) if T._even(C.psi) else 1
    poly = sum((api.rational(c.numerator, c.denominator) * t ** k for k, c in enumerate(C.psi) if c), api._as_expr(0))
    form = t * half / (2 * api.rational(scale.numerator, scale.denominator) * n) * api.log((A + Bp * y) / (A - Bp * y))
    return root_sum(poly, form, t)


def _real_log(A, Bp, y, x, sample):
    """(1/2) log((A + B y) / (A - B y)) up to a constant, real at the sample: the shorter of the quotient form and
    log(A + B y) - sum (m/2) log(g) over the factors g^m of A^2 - B^2 y^2 (each oriented positive)."""
    A, Bp = _short(api.expand(A)), _short(api.expand(Bp))
    num, den = A + Bp * y, A - Bp * y
    q = num / den
    sg = 1 if _value(q, sample).real > 0 else -1
    first = api.log(sg * q) / 2
    norm = api.factor(api.expand(A ** 2 - Bp ** 2 * y ** 2))
    sn = 1 if _value(num, sample).real > 0 else -1
    alt = api.log(sn * num)
    for g in (norm.args if norm.kind == "mul" else [norm]):
        m = 1
        if g.kind == "pow" and g.args[1].is_number():
            g, m = g.args[0], g.args[1]
        if x not in api.free_symbols(g):
            continue
        sgn = 1 if _value(g, sample).real > 0 else -1
        alt = alt - m * api.log(api.expand(sgn * g)) / 2
    return alt if api.leaf_count(alt) < api.leaf_count(first) else first


def _short(p):
    """The shorter of p and its factored form."""
    try:
        f = api.factor(p)
        return f if api.leaf_count(f) < api.leaf_count(p) else p
    except Exception:  # noqa: BLE001
        return p


def _continuous_arg(P, Qp, x, sample, region):
    """arg(P + i Qp) up to a constant, as an atan without a jump on the region (lo, hi) of x: atan(Qp/P) when P
    has no zero there, -atan(P/Qp) when Qp has none, else None."""
    for form, den in ((lambda: api.atan(Qp / P), P), (lambda: -api.atan(P / Qp), Qp)):
        if not _zero_in(den, x, sample, region):
            return form()
    return None


def _zero_in(e, x, sample, region):
    """Whether e (a polynomial in x and sqrt(s)) vanishes somewhere in the open interval region (sampled)."""
    lo, hi = region
    xv = _value(sample[x], sample).real
    import math
    lo = lo if math.isfinite(lo) else xv - 50.0
    hi = hi if math.isfinite(hi) else xv + 50.0
    N = 400
    prev = None
    par = {k: v for k, v in sample.items() if k != x}
    for i in range(1, N):
        t = lo + (hi - lo) * i / N
        try:
            v = _value(e, {**par, x: api.rational(*_float_fraction(t))}).real
        except Exception:  # noqa: BLE001
            return True
        if v == 0 or (prev is not None and (v > 0) != (prev > 0)):
            return True
        prev = v
    return False


def _float_fraction(t):
    from fractions import Fraction
    q = Fraction(t).limit_denominator(10 ** 6)
    return q.numerator, q.denominator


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


_NO_REFLECT = []         # integrate_trig with an interval in progress: the one-sided forms are wanted (definite integrals)


def integrate_trig(f, x, sample, interval=None):
    if interval is None:
        return _integrate_trig(f, x, sample, None)
    _NO_REFLECT.append(1)
    try:
        return _integrate_trig(f, x, sample, interval)
    finally:
        _NO_REFLECT.pop()


def _integrate_trig(f, x, sample, interval=None):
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
            F = _trig_substitute(f, x, arg, c, t, kind, sample, sv, cv, reflect=not _NO_REFLECT)
        except _NotElliptic:
            F = None
        except Exception:  # noqa: BLE001 - another substitution
            F = None
        if F is not None and (best is None or api.leaf_count(F) < api.leaf_count(best)):
            best = F
            if api.leaf_count(best) <= 80:              # compact enough: skip the remaining substitutions
                break
    return best


integrate_trig.__doc__ = _integrate_trig.__doc__


def _trig_substitute(f, x, arg, c, t, kind, sample, sv, cv, reflect=True):
    F = _trig_substitute_branch(f, x, arg, c, t, kind, sample, sv, cv, None)
    if F is None or kind not in ("sin", "cos") or not reflect:
        return F
    return _cos_reflect(F, f, x, arg, c, t, sample, sv, cv, kind)


def _cos_reflect(F, f, x, arg, c, t, sample, sv, cv, kind):
    """F from t = cos(arg) is the antiderivative on the window where sin(arg) has the sign of the sample (sin =
    sig sqrt(1 - t^2)). When the integrand depends on cos(arg) only (the substituted integrand changes sign with sig,
    so the reflection arg -> 2 k pi - arg leaves f unchanged), F is odd about the zero arg0 of sin next to the
    sample: sig sgn(sin arg) (F - F(arg0)) is an antiderivative on the whole interval around arg0 as well (the
    plain F has F' = -f on the other side: sqrt(cos x) on (-pi/2, 0))."""
    import math
    sig = (1 if sv > 0 else -1) if kind == "cos" else (1 if cv > 0 else -1)
    try:
        other = _trig_substitute_branch(f, x, arg, c, t, kind, sample, sv, cv, -sig, raw=True)
        mine = _trig_substitute_branch(f, x, arg, c, t, kind, sample, sv, cv, sig, raw=True)
        if other is None or mine is None:
            return F
        smp = {k: v for k, v in sample.items() if k != x}
        for tv in (api.rational(3, 10), api.rational(11, 20), api.rational(7, 10)):
            a = complex(api.evaluate(api.substitute(mine + other, {**smp, t: tv}), backend="arb", digits=20))
            b = complex(api.evaluate(api.substitute(mine, {**smp, t: tv}), backend="arb", digits=20))
            if abs(a) > 1e-12 * max(1.0, abs(b)):
                return F
    except Exception:  # noqa: BLE001 - keep the one-sided form
        return F
    coef = api.coefficients(api.expand(arg), x)
    if kind == "cos":                                   # the zero of sin next to the sample
        k = round(_value(arg, sample).real / math.pi)
        x0 = (k * api.pi - coef.get(0, api._as_expr(0))) / coef[1]
        S = api.sin(arg)
    else:                                               # the zero of cos
        k = round(_value(arg, sample).real / math.pi - 0.5)
        x0 = ((2 * k + 1) * api.pi / 2 - coef.get(0, api._as_expr(0))) / coef[1]
        S = api.cos(arg)
    try:
        c1 = coef[1]
        u = api.rational(1, 20) / (c1 if _value(c1, sample).real > 0 else -c1)
        smp = {k_: v for k_, v in sample.items() if k_ != x}
        x0n = api.substitute(x0, smp)
        vp, vm = (complex(api.evaluate(api.substitute(F, {**smp, x: x0n + sg * u}), backend="arb", digits=20))
                  for sg in (1, -1))
        if abs(vp - vm) > 1e-12 * max(1.0, abs(vp)):         # not even about arg0: F is analytic across it (asin(sin x) = x)
            return F
    except Exception:  # noqa: BLE001
        return F
    try:
        F0 = api.substitute(F, {x: x0})
        v0 = complex(api.evaluate(F0, backend="arb", digits=20))
        if not (abs(v0.real) < 1e300 and abs(v0.imag) < 1e300) or v0 != v0:
            return sig * S / api.sqrt(S ** 2) * F
        F0 = api.simplify(F0)
        if F0 != 0:
            F = F - F0
    except Exception:  # noqa: BLE001 - no finite value at the zero of sin: no continuity to keep
        pass
    return sig * S / api.sqrt(S ** 2) * F


def _trig_substitute_branch(f, x, arg, c, t, kind, sample, sv, cv, force_sig, raw=False):
    one = api._as_expr(1)
    S, C, dx = None, None, None
    sq = api.sqrt(1 - t ** 2)
    if kind == "sin":                                   # cos = sig sqrt(1 - t^2), dx = dt / (c cos)
        sig = force_sig if force_sig is not None else (1 if cv > 0 else -1)
        S, C = t, sig * sq
        dx = 1 / (c * C)
        tv = api.sin(arg)
    elif kind == "cos":                                 # sin = sig sqrt(1 - t^2), dx = -dt / (c sin)
        sig = force_sig if force_sig is not None else (1 if sv > 0 else -1)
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
    if x in api.free_symbols(g):                        # x outside the trigonometric functions (sin(x)/x): not this route
        return None
    if raw:
        return g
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
                if lo + k * math.pi < av < hi + k * math.pi:        # the branch k of asin(sin), acos(cos)
                    return (arg - k * api.pi) if k % 2 == 0 else ((k + 1) * api.pi - arg if n.name == "acos"
                                                                  else k * api.pi - arg)
            if n.name == "atan" and inner.name == "tan":     # atan(tan(c arg)) = c arg - k pi on the branch
                u = inner.args[0]
                try:
                    cq = api.cancel(u / arg)
                except Exception:  # noqa: BLE001
                    cq = None
                if cq is not None and cq.is_number():
                    import math
                    uv = _value(u, sample).real
                    k = math.floor((uv + math.pi / 2) / math.pi)
                    if abs(uv - k * math.pi) < math.pi / 2:
                        return u - k * api.pi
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
    rho = api.symbol("wsPhR")                       # R as a parameter (rho^2 = b^2 + c^2 is not needed)
    rep = {"sin": (bb * api.sin(y) - cc * api.cos(y)) / rho, "cos": (bb * api.cos(y) + cc * api.sin(y)) / rho}
    a0 = co.get((0, 0), zero)

    def visit(n, new):
        if n.kind == "pow" and E._half_integer(n.args[1]) and api.expand(n.args[0] - base) == 0:
            return (a0 + rho * api.sin(y)) ** n.args[1]          # a + b sin + c cos = a + R sin y
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("sin", "cos", "tan", "cot", "sec", "csc") and api.expand(n.args[0] - arg) == 0:
            sn, cn = rep["sin"], rep["cos"]
            return {"sin": sn, "cos": cn, "tan": sn / cn, "cot": cn / sn, "sec": 1 / cn, "csc": 1 / sn}[n.name]
        if n.kind == "pow" and E._half_integer(n.args[1]):    # a + R sin y: the cos y terms cancel
            return api.together(api.expand(n.args[0])) ** n.args[1]
        return n
    g = _walk(f, visit, {}) / c                     # dx = dy / c
    g = api.expand(g)                               # the cos y terms of b sin + c cos cancel
    if any(n.kind == "pow" and E._half_integer(n.args[1]) and
           {m.name for m in E._calls(n.args[0]) if m.name in ("sin", "cos")} == {"sin", "cos"} for n in E._pows(g)):
        return None                                 # still mixed: not of this form
    smp = dict(sample)
    smp[y] = api.substitute(arg + delta, sample)
    smp[rho] = api.substitute(R, sample) if sample else R
    G = integrate_trig(g, y, smp)
    if G is None:
        return None
    G = api.substitute(G, {rho: R})

    def back(n, new):
        n = api.rebuild(n, new) if new else n
        if n.kind == "call" and n.name in ("sin", "cos") and api.expand(n.args[0] - y) == 0:
            sx, cx = api.sin(arg), api.cos(arg)
            return (bb * sx + cc * cx) / R if n.name == "sin" else (bb * cx - cc * sx) / R
        return n
    G = api.substitute(_walk(G, back, {}), {y: arg + delta})
    try:
        with E.region({x}):
            C = E.compact(G, sample)
        if api.leaf_count(C) < api.leaf_count(G) and E._evaluable(C, sample):
            G = C
    except Exception:  # noqa: BLE001
        pass
    return G
