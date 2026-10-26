"""Parametric definite integrals (integration plan D3).

- Creative telescoping (Almkvist-Zeilberger) for hyperexponential integrands f(x, t) (f_x/f and f_t/f
  rational): an operator L = sum c_j(t) D_t^j and a certificate G = R(x, t) f with L f = D_x G, found by an
  ansatz for R (denominator from those of f_x/f and the D_t^j f/f, numerator degree increasing) and an exact
  linear solve over Q(t). Then int_a^b f dx = F(t) satisfies L F = G(b) - G(a); the equation is solved by
  dsolve and the constants fixed by values of F (and its derivatives) at a point t0 computed by the
  integrator. Trigonometric factors are split into exponentials; an even integrand on (0, oo) is half the
  real line, where the certificates vanish.
- Differentiation under the integral sign: F'(t) = int_a^b f_t dx when that integral has a closed form, then
  F = int F' dt + F(t0).
- Moments of complete elliptic integrals int_0^1 g(k) K(k^2) dk, int_0^1 g(k) E(k^2) dk (and the
  parameter forms K(m), E(m)) for polynomials g, through K(m) = int_0^1 dt/sqrt((1 - t^2)(1 - m t^2)): the
  inner integral is elementary (asin(t)/t, sqrt(1 - t^2), ...) and the outer one goes to hyperlogarithms after
  t = 2u/(1 + u^2) (G&R 6.141-6.149: int_0^1 K(k) dk = 2 G, int_0^1 k K(k) dk = 1, ...).

``creativeTelescoping(f, x, t)`` returns the operator and certificate, ``parametricODE(f, x, a, b, t)`` the
differential equation of the integral (when it is not solved in closed form).
"""

from __future__ import annotations

import contextvars

from . import api
from .api import diff, expand, fraction, number, rational, sqrt, substitute, together
from .definite import NotApplicable, calls, depends, factors, isinf, isrational, pcoeffs, simp, terms
from .errors import UnsupportedDomainError, WolfSymbError


def solve_linear(eqs, unknowns):
    from .algebra import solve_linear as sl
    return sl(eqs, unknowns)


def dsolve(eq, y):
    from .calculus import dsolve as ds
    return ds(eq, y)

__all__ = ["creativeTelescoping", "parametricODE", "ellipticMoment"]

_DEPTH: contextvars.ContextVar = contextvars.ContextVar("wolfsymb_telescoping_depth", default=0)
_TRIG = ("sin", "cos", "sinh", "cosh")


# ---------------------------------------------------------------------------------------------- AZ


def _lcm(a, b, x):
    g = api.gcd_poly(a, b)
    return together(a * b / g)


def _xpart(d, x):
    """The factors of the polynomial d that depend on x."""
    out = number(1)
    for fac in factors(api.factor(d)):
        if depends(fac, x):
            out = out * fac
    return out


def creativeTelescoping(f, x, t, maxorder: int = 3, maxdegree: int = 8):
    """For a hyperexponential f(x, t): (coefficients [c_0, ..., c_r] in t, certificate G) with
    sum c_j D_t^j f = D_x G, of the smallest order found; None when none is found."""
    f = api._as_expr(f)
    u = together(diff(f, x) / f)
    v = together(diff(f, t) / f)
    if not (isrational(u, x) and isrational(u, t) and isrational(v, x) and isrational(v, t)):
        return None
    p = [number(1)]
    for _ in range(maxorder):
        p.append(together(diff(p[-1], t) + v * p[-1]))
    for r in range(1, maxorder + 1):
        den = _xpart(fraction(u)[1], x)
        for j in range(r + 1):
            den = _lcm(den, _xpart(fraction(p[j])[1], x), x)
        dd = max(pcoeffs(den, x)) if depends(den, x) else 0
        for deg in range(0, maxdegree + dd + 1):
            cs = [api.symbol(f"aztc{j}") for j in range(r + 1)]
            qs = [api.symbol(f"aztq{k}") for k in range(deg + 1)]
            Q = sum((q * x ** k for k, q in enumerate(qs)), number(0))
            R = Q / den
            E = sum((c * pj for c, pj in zip(cs, p)), number(0)) - diff(R, x) - u * R
            num = fraction(together(E))[0]
            eqs = list(api.coefficients(expand(num), x).values())
            try:
                sol = solve_linear(eqs, cs + qs)
            except WolfSymbError:
                continue
            if not sol.consistent or not sol.free:
                continue
            for fr in sol.free:
                assign = {s: (number(1) if s == fr else number(0)) for s in sol.free}
                cv = [simp(substitute(sol[c], assign)) if c in sol else assign.get(c, number(0)) for c in cs]
                if all(c == 0 for c in cv) or cv[-1] == 0:
                    continue
                qv = [substitute(sol[q], assign) if q in sol else assign.get(q, number(0)) for q in qs]
                Rv = together(sum((q * x ** k for k, q in enumerate(qv)), number(0)) / den)
                # normalise: leading coefficient 1
                lead = cv[-1]
                cv = [simp(c / lead) for c in cv]
                G = simp(Rv / lead) * f
                return cv, G
    return None


def _boundary(G, x, point, side, sample=None):
    """G at an endpoint (a limit); when the limit is not decided, 0 if |G| visibly vanishes there at the
    sample (|G| < 1e-30 at two points approaching the endpoint)."""
    from .calculus import _at
    try:
        return _at(G, x, point, side)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        pass
    if sample is None:
        raise UnsupportedDomainError("boundary term not decided")
    from .definite import numval
    vals = []
    for eps in (rational(1, 10 ** 6), rational(1, 10 ** 9)):
        if isinf(point):
            p0 = (1 / eps) if str(point) == "oo" else -(1 / eps)
        else:
            p0 = point + eps if side == "+" else point - eps
        try:
            vals.append(abs(numval(G, {**sample, x: p0}, 30)))
        except Exception:  # noqa: BLE001
            raise UnsupportedDomainError("boundary term not decided")
    if vals[0] < 1e-20 and vals[1] < vals[0] + 1e-300:
        return number(0)
    raise UnsupportedDomainError("boundary term not decided")


def parametricODE(f, x, a, b, t, assume=None, sample=None):
    """{"operator": [c_0..c_r], "inhomogeneity": h(t), "certificate": G, "equation": expression in y(t)}:
    sum c_j F^(j)(t) = h(t) for F(t) = int_a^b f dx (creative telescoping), or None."""
    f = api._as_expr(f)
    ct = creativeTelescoping(f, x, t)
    if ct is None:
        return None
    cs, G = ct
    try:
        if sample is None:
            from .calculus import _assumption_sample, _sample_values
            sample = _assumption_sample(assume, {t}) if assume is not None else _sample_values(t)
        h = simp(_boundary(G, x, b, "-", sample) - _boundary(G, x, a, "+", sample))
    except (WolfSymbError, ValueError):
        return None
    y = api.function("y", 1)
    eq = sum((c * diff(y(t), t, j) if j else c * y(t) for j, c in enumerate(cs)), number(0)) - h
    return {"operator": cs, "inhomogeneity": h, "certificate": G, "equation": eq}


# ---------------------------------------------------------------------------------------------- solving


def _region_ok(prob, t, p0, strict):
    from .calculus import _relations
    if prob.assume is None:
        return not (strict and p0 == 0)
    smp = getattr(prob, "sample", None) or getattr(getattr(prob, "prob", None), "sample", None) or {}
    others = {k: v for k, v in smp.items() if k != t}
    for l, r, _ in _relations(prob.assume):
        try:
            d = complex(api.evaluate(substitute(r - l, {**others, t: p0}), backend="arb", digits=15))
        except Exception:  # noqa: BLE001
            return False
        if d.real < 0 or (strict and d.real <= 0):
            return False
    return True


def _candidates(prob, t):
    """[(t0, interior)] points where initial values are taken: interior points give F and its derivatives,
    boundary points of the region only F (F need not be differentiable there)."""
    out = []
    for p0 in (number(0), number(1), rational(1, 2), number(2), rational(1, 3)):
        if _region_ok(prob, t, p0, True):
            out.append((p0, True))
        elif _region_ok(prob, t, p0, False):
            out.append((p0, False))
    return out


def unwrap(v, sample):
    """The value of piecewise(v1, c1, ..., default) whose condition holds at the sample (None if none)."""
    if not (isinstance(v, api.Expr) and v.kind == "call" and v.name == "piecewise"):
        return v
    args = list(v.args)
    for i in range(0, len(args) - 1, 2):
        try:
            ok = api.truth(args[i + 1], sample)
        except Exception:  # noqa: BLE001
            return None
        if ok is True:
            return args[i]
    return None


def _value_at(prob, f, t, t0, order):
    """[F(t0), F'(t0), ...] (order values), computed by the integrator; None when one fails."""
    vals = []
    g = f
    from .besselint import has_singular_node
    for j in range(order):
        try:
            gt = substitute(g, {t: t0})
            if has_singular_node(gt):
                return None                           # the integrand is infinite at t0
            v = prob.recurse(gt, prob.x, prob.a, prob.b)
        except (WolfSymbError, ValueError, ZeroDivisionError):
            return None
        smp = getattr(prob, "sample", None) or getattr(getattr(prob, "prob", None), "sample", None) or {}
        v = unwrap(v, {k: val for k, val in smp.items() if k != t})
        if v is None:
            return None
        vals.append(v)
        g = diff(g, t)
    return vals


def _growth_conditions(prob, sol, t, consts):
    """C_i = 0 for the basis solutions that grow exponentially as t -> oo (when the region extends to
    infinity and the integral stays bounded there)."""
    from .definite import numval
    if not _region_ok(prob, t, number(40), True):
        return []
    eqs = []
    smp = getattr(prob, "sample", None) or {}
    others = {k: v for k, v in smp.items() if k != t}
    for c in consts:
        phi = diff(sol, c)
        try:
            v4, v40 = abs(numval(phi, {**others, t: number(4)})), abs(numval(phi, {**others, t: number(40)}))
        except Exception:  # noqa: BLE001
            continue
        if v40 > 1e8 * max(v4, 1e-300):
            eqs.append(c)
    return eqs


def _fix_constants(prob, sol, t, f, order):
    """The particular solution of the general solution sol with values matching F at some t0."""
    consts = sorted((s for s in api.free_symbols(sol) if str(s).startswith("C") and str(s)[1:].isdigit()), key=str)
    if not consts:
        return sol
    for t0, interior in _candidates(prob, t):
        vals = _value_at(prob, f, t, t0, len(consts) if interior else 1)
        if vals is None:
            continue
        lim = _fix_by_series(prob, sol, t, t0, vals[0], consts)
        if lim is not None:
            return lim
        eqs = []
        g = sol
        try:
            for j, val in enumerate(vals):
                eqs.append(together(substitute(g, {t: t0}) - val))
                g = diff(g, t)
            if not interior and len(consts) > 1:
                eqs += _growth_conditions(prob, sol, t, consts)
            if any("zoo" in str(e) or "Indeterminate" in str(e) for e in eqs):
                continue
            ls = solve_linear(eqs, consts)
        except (WolfSymbError, ValueError, ZeroDivisionError):
            continue
        if not ls.consistent or ls.free:
            continue
        return substitute(sol, {c: ls[c] for c in consts})
    for fix in (lambda: _fix_by_laplace(prob, sol, t, f, consts), lambda: _fix_by_infinity(prob, sol, t, consts),
                lambda: _fix_by_numeric(prob, sol, t, f, consts)):
        r = fix()
        if r is not None:
            return r
    return None


def _fix_by_laplace(prob, sol, t, f, consts):
    """Integrals int_a^oo exp(-t x) g(x) dx (a finite, g regular at a): F ~ exp(-t a) g(a)/t as t -> oo (Laplace).
    Constants of basis functions that grow exponentially are 0; the last one follows from the leading
    asymptotics of sol (K_nu(z) ~ sqrt(pi/(2 z)) exp(-z), I_nu(z) ~ exp(z)/sqrt(2 pi z))."""
    x = prob.x
    if isinf(prob.a) or not (isinf(prob.b) and str(prob.b) == "oo") or depends(prob.a, t):
        return None
    g = simp(f * api.exp(t * x))
    if depends(g, t):
        return None
    try:
        ga = simp(substitute(g, {x: prob.a}))
    except WolfSymbError:
        return None
    if "zoo" in str(ga) or "Indeterminate" in str(ga) or ga == 0 or "oo" in str(ga):
        return None
    zero = [c for c in _growth_conditions(prob, sol, t, consts)]
    sol0 = substitute(sol, {c: number(0) for c in zero})
    rest = [c for c in consts if c not in zero]
    if len(rest) != 1:
        return None
    c = rest[0]
    from .definite import rewrite

    def lead(n):
        if n.kind == "call" and n.name == "besselK" and len(n.args) == 2:
            return sqrt(api.pi / (2 * n.args[1])) * api.exp(-n.args[1])
        if n.kind == "call" and n.name == "besselI" and len(n.args) == 2:
            return api.exp(n.args[1]) / sqrt(2 * api.pi * n.args[1])
        return n
    scale = t * api.exp(t * prob.a)
    try:
        lh = api.limit(simp(rewrite(together(diff(sol0, c) * scale), lead)), t, api.oo)
        lp = api.limit(simp(rewrite(together(substitute(sol0, {c: number(0)}) * scale), lead)), t, api.oo)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return None
    for v in (lh, lp):
        if not isinstance(v, api.Expr) or any(w in str(v) for w in ("oo", "Unknown", "Indeterminate", "zoo")):
            return None
    if lh == 0:
        return None
    return substitute(sol0, {c: simp((ga - lp) / lh)})


def _fix_by_infinity(prob, sol, t, consts):
    """One constant: sol = C phi + psi with lim_(t -> oo) = 0 (the integrand tends to 0 pointwise, as K_0(t x));
    C = -lim psi / lim phi when both limits are finite and the first is not 0. The caller's numerical comparison
    with the integral guards the choice."""
    if len(consts) != 1 or not _region_ok(prob, t, number(40), True):
        return None
    c = consts[0]
    phi = together(diff(sol, c))
    psi = substitute(sol, {c: number(0)})
    try:
        lp, lh = api.limit(psi, t, api.oo), api.limit(phi, t, api.oo)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return None
    for v in (lp, lh):
        if not isinstance(v, api.Expr) or any(w in str(v) for w in ("oo", "Unknown", "Indeterminate", "zoo")):
            return None
    if lh == 0:
        return None
    return substitute(sol, {c: simp(-lp / lh)})


def _fix_by_numeric(prob, sol, t, f, consts):
    """One constant C of sol = C phi + psi, from the numerical integral at three parameter points: C is read at
    the first point, recognised as a rational multiple of 1, pi, sqrt(pi), log 2 or 1/pi (the last resort when no
    exact value of the integral is available) and must reproduce the other two points to 15 digits."""
    if len(consts) != 1:
        return None
    import math
    from fractions import Fraction
    from .definite import numeric
    c = consts[0]
    phi, psi = together(diff(sol, c)), substitute(sol, {c: number(0)})
    smp = getattr(prob, "sample", None) or {}
    others = {k: v for k, v in smp.items() if k != t}
    pts = [p for p in (rational(3, 2), number(2), rational(5, 2), rational(7, 4), number(3), rational(1, 2), rational(1, 3))
           if _region_ok(prob, t, p, True)]
    rows = []
    for p in pts:
        try:
            fv = substitute(f, {**others, t: p})
            num, tol, _ = numeric(fv, prob.x, prob.a, prob.b, 20)
            ph = complex(api.evaluate(substitute(phi, {**others, t: p}), backend="arb", digits=25))
            ps = complex(api.evaluate(substitute(psi, {**others, t: p}), backend="arb", digits=25))
        except Exception:  # noqa: BLE001
            continue
        if abs(ph) < 1e-12:
            continue
        rows.append(((num - ps) / ph, tol / abs(ph)))
        if len(rows) == 3:
            break
    if len(rows) < 3:
        return None
    cvals = [r[0] for r in rows]
    if max(abs(v - cvals[0]) for v in cvals) > 10 * max(r[1] for r in rows) + 1e-12:
        return None
    c0 = cvals[0]
    if abs(c0.imag) > 1e-9:
        return None
    for name, base, expr in (("1", 1.0, number(1)), ("pi", math.pi, api.pi), ("sqrt(pi)", math.sqrt(math.pi), api.sqrt(api.pi)),
                             ("log 2", math.log(2), api.log(2)), ("1/pi", 1 / math.pi, 1 / api.pi)):
        q = Fraction(c0.real / base).limit_denominator(1000)
        if abs(c0.real / base - float(q)) < 1e-9 * max(1.0, abs(c0.real / base)):
            return substitute(sol, {c: rational(q.numerator, q.denominator) * expr})
    return None


def _fix_by_series(prob, sol, t, t0, val, consts):
    """The particular solution with lim_(t -> t0+) sol = val: in sol = sum C_i phi_i + phi_p, the Laurent
    coefficients of negative order cancel and the constant terms give val; a basis function whose expansion
    fails or is infinite at t0 (log terms, K_0 at 0) gets C_i = 0. None when this does not fix the constants."""
    smp = getattr(prob, "sample", None) or getattr(getattr(prob, "prob", None), "sample", None) or {}
    others = {k: v for k, v in smp.items() if k != t}
    zero = {c: number(0) for c in consts}
    parts = {c: together(diff(sol, c)) for c in consts}
    parts[None] = substitute(sol, zero)

    def expansion(e):
        try:
            ser = api.series(e, t, t0, 1)
        except Exception:  # noqa: BLE001
            return None
        if not hasattr(ser, "terms"):
            return None
        out = {}
        for k, c in ser.terms():
            out[k] = c
            if k <= 0:
                try:
                    v = complex(api.evaluate(substitute(c, others), backend="arb", digits=15))
                    if v != v or abs(v) > 1e300:
                        return None
                except Exception:  # noqa: BLE001
                    return None
        return out
    exps = {c: expansion(e) for c, e in parts.items()}
    if exps[None] is None:
        return None
    eqs = [c for c in consts if exps[c] is None]          # singular basis functions: excluded
    orders = set()
    for c, ex in exps.items():
        if ex is not None:
            orders |= {k for k in ex if k <= 0}
    for k in sorted(orders):
        lhs = sum((cc * exps[cc].get(k, number(0)) for cc in consts if exps[cc] is not None), number(0)) + \
            exps[None].get(k, number(0))
        eqs.append(together(lhs - (val if k == 0 else number(0))))
    if not eqs:
        return None
    try:
        ls = solve_linear(eqs, consts)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return None
    if not ls.consistent or ls.free:
        return None
    return substitute(sol, {c: ls[c] for c in consts})


def _solve_ode(prob, info, t, f):
    y = api.function("y", 1)
    try:
        sol = dsolve(info["equation"], y(t))
    except (WolfSymbError, ValueError, NotImplementedError):
        return None
    if isinstance(sol, (list, tuple)):
        sol = sol[0] if sol else None
    if sol is None or not isinstance(sol, api.Expr):
        return None
    return _fix_constants(prob, sol, t, f, len(info["operator"]) - 1)


def _hyperexp_pieces(f, x):
    """f as a sum of hyperexponential terms (trigonometric factors as exponentials, terms with the same
    exponential grouped)."""
    from .trig import trig_to_exp
    g = expand(trig_to_exp(f)) if calls(f, _TRIG) else expand(f)
    groups = {}
    for term in terms(g):
        ex = number(0)
        rest = number(1)
        for fac in factors(term):
            if fac.kind == "call" and fac.name == "exp":
                ex = ex + fac.args[0]
            else:
                rest = rest * fac
        key = together(ex)
        groups[key] = groups.get(key, number(0)) + rest
    return [together(r) * api.exp(k) for k, r in groups.items() if together(r) != 0]


def _az(prob, t):
    """int f by creative telescoping (pieces over the real line for even integrands on (0, oo))."""
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    half = False
    lo, hi = a, b
    if not isinf(a) and a == 0 and isinf(b) and str(b) == "oo":
        from .residues import _even
        if _even(f, x, prob):
            half, lo = True, -api.oo
    pieces = _hyperexp_pieces(f, x) if (isinf(lo) and isinf(hi)) or calls(f, _TRIG) else [f]
    if len(pieces) > 1 and not (isinf(lo) and isinf(hi)):
        return None
    total = number(0)
    for piece in pieces:
        sub = _SubProblem(prob, piece, lo, hi)
        info = parametricODE(piece, x, lo, hi, t, prob.assume, prob.sample)
        if info is None:
            return None
        F = _solve_ode(sub, info, t, piece)
        if F is None:
            return None
        total = total + F
    return total / 2 if half else total


class _SubProblem:
    """A view of a Problem with another integrand and interval (for initial values)."""

    def __init__(self, prob, f, a, b):
        self.prob, self.f, self.x, self.a, self.b, self.assume = prob, f, prob.x, a, b, prob.assume

    def recurse(self, f, x, a, b, assume=None):
        return self.prob.recurse(f, x, a, b, assume)


def _feynman(prob, t):
    """F' = int f_t dx in closed form, then F = int F' dt + F(t0)."""
    f, x = prob.f, prob.x
    ft = together(diff(f, t))
    try:
        Fp = prob.recurse(ft, x, prob.a, prob.b, prob.assume)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return None
    Fp = unwrap(Fp, getattr(prob, "sample", {}))
    if Fp is None:
        return None
    from .calculus import integrate
    try:
        F = integrate(Fp, t)
    except (WolfSymbError, ValueError, ZeroDivisionError):
        return None
    C = api.symbol("C1")
    return _fix_constants(prob, F + C, t, f, 1)


def route(prob):
    """D3 route: one parameter t, limits free of t (holonomic integrands: any parameter as t)."""
    if any(c.name in _HOLONOMIC_HEADS for c in calls(prob.f) if depends(c, prob.x)) and prob.params:
        depth = _DEPTH.get()
        if depth >= 2:
            return None
        tok = _DEPTH.set(depth + 1)
        try:
            for t in sorted(prob.params, key=str, reverse=True):
                if any(depends(v, t) for v in (prob.a, prob.b) if not isinf(v)):
                    continue
                try:
                    v = _holonomic(prob, t)
                except (WolfSymbError, NotApplicable, ValueError, ZeroDivisionError, TypeError, KeyError):
                    v = None
                if v is not None:
                    return v
        finally:
            _DEPTH.reset(tok)
        return None
    if len(prob.params) != 1:
        return None
    t = next(iter(prob.params))
    if any(depends(v, t) for v in (prob.a, prob.b) if not isinf(v)):
        return None
    depth = _DEPTH.get()
    if depth >= 2:
        return None
    tok = _DEPTH.set(depth + 1)
    try:
        allowed = {"exp", "sin", "cos", "sinh", "cosh"}
        if all(c.name in allowed for c in calls(prob.f) if depends(c, prob.x)):
            try:
                v = _az(prob, t)
            except (WolfSymbError, NotApplicable, ValueError, ZeroDivisionError, TypeError, KeyError):
                v = None
            if v is not None:
                return v
        return _feynman(prob, t)
    finally:
        _DEPTH.reset(tok)


# ---------------------------------------------------------------------------------------------- K, E


def _jn(n, t, cache):
    """int_0^1 k^n (1 - t^2 k^2)^(-1/2) dk for 0 < t < 1."""
    if n in cache:
        return cache[n]
    s = sqrt(1 - t ** 2)
    if n == 0:
        v = api.asin(t) / t
    elif n == 1:
        v = (1 - s) / t ** 2
    else:
        v = ((n - 1) * _jn(n - 2, t, cache) - s) / (n * t ** 2)
    cache[n] = v
    return v


def ellipticMoment(g, x, kind: str = "K"):
    """int_0^1 g(x) K(x^2) dx (kind "K") or int_0^1 g(x) E(x^2) dx (kind "E") for a polynomial g, exactly
    (hyperlogarithms after the swap with K(m) = int_0^1 dt/sqrt((1 - t^2)(1 - m t^2)))."""
    from .hyperint import hyperlogIntegrate
    t = api.symbol("ellmomt")
    cs = pcoeffs(g, x)
    cache = {}
    inner = number(0)
    for n, c in cs.items():
        if kind == "K":
            inner = inner + c * _jn(n, t, cache)
        else:
            inner = inner + c * (_jn(n, t, cache) - t ** 2 * _jn(n + 2, t, cache))
    integrand = together(inner) / sqrt(1 - t ** 2)
    return hyperlogIntegrate(integrand, t, 0, 1)


def ellipticroute(prob):
    """int_0^1 g K(h) or g E(h) with h = c x^2 or c x (c = 1) and polynomial g."""
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    if prob.params or isinf(a) or isinf(b) or a != 0 or b != 1:
        return None
    total = number(0)
    for term in terms(expand(f)):
        ell = [fac for fac in factors(term) if fac.kind == "call" and fac.name in ("ellipticK", "ellipticE")
               and len(fac.args) == 1]
        if len(ell) != 1:
            return None
        e = ell[0]
        g = together(term / e)
        if not isrational(g, x) or depends(fraction(g)[1], x):
            return None
        m = e.args[0]
        kind = "K" if e.name == "ellipticK" else "E"
        if together(m - x ** 2) == 0:
            total = total + ellipticMoment(g, x, kind)
        elif together(m - x) == 0:               # x = y^2: int_0^1 2 y g(y^2) K(y^2) dy
            y = api.symbol("ellmomy")
            total = total + ellipticMoment(expand(2 * y * substitute(g, {x: y ** 2})), y, kind)
        else:
            return None
    return total


# ---------------------------------------------------------------------------------------------- holonomic (Chyzak)
#
# Creative telescoping for holonomic integrands (Chyzak's algorithm in the form of Koutschan's ansatz): the
# integrand f(x, t) is the first component of a vector F of functions with a Pfaffian system
#     d/dx F = A(x, t) F,   d/dt F = B(x, t) F       (A, B matrices of rational functions),
# built by closure from hyperexponential factors and special functions g(u) of a rational argument u(x, t) that
# satisfy a second-order linear ODE (Bessel J, Y, I, K, Airy, the complete elliptic integrals K, E, 2F1, 1F1,
# 0F1): the vector (g(u), g'(u)) of each factor, products by Kronecker sums. In the module spanned by the
# components, D_t^j f = v_j . F with v_0 = e_0, v_(j+1) = d/dt v_j + v_j B. A telescoper sum_j c_j(t) D_t^j and a
# certificate Q = q . F (q rational in x) satisfy
#     sum_j c_j v_j = d/dx q + q A          (componentwise),
# a linear system for the c_j and the numerators of q (a denominator guessed from those of A, B and the v_j,
# numerator degree increasing) over Q(t, parameters). Then int_a^b f dx = Y(t) solves sum_j c_j Y^(j) = [Q]_a^b.

def _second_order(name, args, u):
    """(p, q, derivative expression) with g'' = p(u) g' + q(u) g for the special function g(u) = name(args...,
    u), or None. u is a fresh symbol standing for the argument."""
    one = number(1)
    if name in ("besselJ", "besselY", "besselI", "besselK"):
        nu = args[0]
        g = getattr(api, name)(nu, u)
        dg = diff(g, u)
        if name in ("besselJ", "besselY"):          # g'' = -g'/u - (1 - nu^2/u^2) g
            return together(-1 / u), together(nu ** 2 / u ** 2 - one), dg
        return together(-1 / u), together(one + nu ** 2 / u ** 2), dg     # I, K: g'' = -g'/u + (1 + nu^2/u^2) g
    if name in ("airyAi", "airyBi"):
        g = getattr(api, name)(u)
        return number(0), u, diff(g, u)
    if name in ("legendreP", "legendreQ"):
        # (1 - u^2) g'' - 2 u g' + (n (n + 1) - m^2/(1 - u^2)) g = 0, every type (Ferrers and Hobson alike)
        n = args[0]
        m = args[1] if len(args) >= 2 else number(0)
        g = getattr(api, name)(*args, u)
        d = 1 - u * u
        return together(2 * u / d), together((m ** 2 / d - n * (n + 1)) / d), diff(g, u)
    if name in ("sin", "cos"):                      # g'' = -g
        return number(0), number(-1), diff(getattr(api, name)(u), u)
    if name in ("sinh", "cosh"):                    # g'' = g
        return number(0), number(1), diff(getattr(api, name)(u), u)
    if name == "ellipticK":
        # m (1 - m) K'' + (1 - 2 m) K' - K/4 = 0
        g = api.ellipticK(u)
        return together(-(1 - 2 * u) / (u * (1 - u))), together(one / (4 * u * (1 - u))), diff(g, u)
    if name == "ellipticE" and len(args) == 0:
        # m (1 - m) E'' + (1 - m) E' + E/4 = 0
        g = api.ellipticE(u)
        return together(-(1 - u) / (u * (1 - u))), together(-one / (4 * u * (1 - u))), diff(g, u)
    if name == "hypergeometric2F1":
        a, b, c = args
        g = api.hypergeometric2F1(a, b, c, u)
        return together(-(c - (a + b + 1) * u) / (u * (1 - u))), together(a * b / (u * (1 - u))), diff(g, u)
    if name == "hypergeometric1F1":
        a, b = args
        g = api.hypergeometric1F1(a, b, u)
        return together(-(b - u) / u), together(a / u), diff(g, u)
    if name == "hypergeometric0F1":
        (b,) = args
        g = api.hypergeometric0F1(b, u)
        return together(-b / u), together(one / u), diff(g, u)
    return None


_HOLONOMIC_HEADS = ("besselJ", "besselY", "besselI", "besselK", "airyAi", "airyBi", "ellipticK", "ellipticE",
                    "hypergeometric2F1", "hypergeometric1F1", "hypergeometric0F1", "legendreP", "legendreQ")
_HOLONOMIC_FACTORS = _HOLONOMIC_HEADS + ("sin", "cos", "sinh", "cosh")      # factors of the Pfaffian systems


def _kron(A, B):
    n, m = len(A), len(B)
    return [[A[i // m][j // m] * B[i % m][j % m] for j in range(n * m)] for i in range(n * m)]


def _eye(n):
    return [[number(1) if i == j else number(0) for j in range(n)] for i in range(n)]


def _ksum(A, B):
    """A (x) I + I (x) B."""
    n, m = len(A), len(B)
    K1, K2 = _kron(A, _eye(m)), _kron(_eye(n), B)
    return [[together(K1[i][j] + K2[i][j]) for j in range(n * m)] for i in range(n * m)]


def holonomicSystem(f, x, t):
    """(F, A, B): a vector F of functions with F[0] = f, d/dx F = A F and d/dt F = B F (matrices of rational
    functions in x, t and the parameters), for f a product of a hyperexponential factor and special functions of
    rational arguments with second-order ODEs; None otherwise."""
    f = api._as_expr(f)
    hyper, specials = number(1), []
    for fac in factors(f):
        base, k = (fac.args[0], fac.args[1]) if fac.kind == "pow" else (fac, number(1))
        if base.kind == "call" and base.name in _HOLONOMIC_FACTORS and (depends(base, x) or depends(base, t)):
            from .definite import intvalue
            m = intvalue(k)
            if m is None or not 1 <= m <= 3:
                return None
            specials += [base] * m                 # g^m: the product system of m copies
        else:
            hyper = hyper * fac
    # the hyperexponential part
    hx, ht = together(diff(hyper, x) / hyper), together(diff(hyper, t) / hyper)
    for r in (hx, ht):
        if not (isrational(r, x) and isrational(r, t)):
            return None
    F, A, B = [hyper], [[hx]], [[ht]]
    us = api.symbol("holou")
    for s in specials:
        arg = s.args[-1]
        if not (isrational(arg, x) and isrational(arg, t)):
            return None
        info = _second_order(s.name, list(s.args[:-1]), us)
        if info is None:
            return None
        p, q, dg = info
        if any(depends(c, x) or depends(c, t) for c in s.args[:-1]):
            return None
        pu, qu = substitute(p, {us: arg}), substitute(q, {us: arg})
        M = [[number(0), number(1)], [qu, pu]]
        ux, ut = together(diff(arg, x)), together(diff(arg, t))
        Mx = [[together(ux * e) for e in row] for row in M]
        Mt = [[together(ut * e) for e in row] for row in M]
        G = [s, substitute(dg, {us: arg})]
        F = [a * g for a in F for g in G]
        A, B = _ksum(A, Mx), _ksum(B, Mt)
    return F, A, B


def _rowmat(v, M):
    n = len(v)
    return [together(sum((v[a] * M[a][b] for a in range(n)), number(0))) for b in range(n)]


def holonomicTelescoping(f, x, t, maxorder: int = 3, maxdegree: int = 6):
    """For a holonomic f(x, t) (see holonomicSystem): (coefficients [c_0, ..., c_r] in t, certificate Q) with
    sum c_j D_t^j f = D_x Q, of the smallest order found (Chyzak's algorithm by Koutschan's ansatz); None when
    none is found within the bounds."""
    sysm = holonomicSystem(f, x, t)
    if sysm is None:
        return None
    F, A, B = sysm
    n = len(F)
    vs = [[number(1)] + [number(0)] * (n - 1)]
    for _ in range(maxorder):
        v = vs[-1]
        dv = [together(diff(c, t)) for c in v]
        vb = _rowmat(v, B)
        vs.append([together(dv[i] + vb[i]) for i in range(n)])
    from .api import fraction as _fr
    for r in range(1, maxorder + 1):
        den = number(1)
        for row in A:
            for e in row:
                den = _lcm(den, _xpart(_fr(e)[1], x), x)
        for j in range(r + 1):
            for e in vs[j]:
                den = _lcm(den, _xpart(_fr(e)[1], x), x)
        dd = max(pcoeffs(den, x)) if depends(den, x) else 0
        for deg in range(0, maxdegree + dd + 1):
            cs = [api.symbol(f"chzc{j}") for j in range(r + 1)]
            qs = [[api.symbol(f"chzq{b}x{k}") for k in range(deg + 1)] for b in range(n)]
            q = [together(sum((qq * x ** k for k, qq in enumerate(qs[b])), number(0)) / den) for b in range(n)]
            qA = _rowmat(q, A)
            eqs = []
            for b in range(n):
                E = sum((cs[j] * vs[j][b] for j in range(r + 1)), number(0)) - diff(q[b], x) - qA[b]
                num = _fr(together(E))[0]
                if num != 0:
                    eqs += list(api.coefficients(expand(num), x).values()) if depends(num, x) else [num]
            unknowns = cs + [s for row in qs for s in row]
            try:
                sol = solve_linear(eqs, unknowns)
            except WolfSymbError:
                continue
            if not sol.consistent or not sol.free:
                continue
            for fr in sol.free:
                assign = {s: (number(1) if s == fr else number(0)) for s in sol.free}
                cv = [simp(substitute(sol[c], assign)) if c in sol else assign.get(c, number(0)) for c in cs]
                if all(c == 0 for c in cv) or cv[-1] == 0:
                    continue
                lead = cv[-1]
                cv = [simp(c / lead) for c in cv]
                qv = []
                for b in range(n):
                    coeffs = [substitute(sol[s], assign) if s in sol else assign.get(s, number(0)) for s in qs[b]]
                    qv.append(together(sum((c * x ** k for k, c in enumerate(coeffs)), number(0)) / den / lead))
                Q = sum((simp(qv[b]) * F[b] for b in range(n)), number(0))
                return cv, Q
    return None


def _holonomic(prob, t):
    """int f by holonomic creative telescoping: the telescoper's ODE with the boundary terms of the
    certificate, solved by dsolve, constants from values of the integral at points t0 (computed by the
    integrator) or growth conditions."""
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    ct = holonomicTelescoping(f, x, t)
    if ct is None:
        return None
    cs, Q = ct
    sample = dict(prob.sample)
    try:
        h = simp(_boundary(Q, x, b, "-", sample) - _boundary(Q, x, a, "+", sample))
    except (WolfSymbError, ValueError):
        return None
    y = api.function("y", 1)
    eq = sum((c * diff(y(t), t, j) if j else c * y(t) for j, c in enumerate(cs)), number(0)) - h
    info = {"operator": cs, "inhomogeneity": h, "certificate": Q, "equation": eq}
    _LAST_HOLONOMIC.clear()
    _LAST_HOLONOMIC.update(info)
    _decay_conditions(prob, f, x)
    v = _solve_ode(prob, info, t, f)
    return None if v is None else _square_roots_at_sample(prob, v)


def _decay_conditions(prob, f, x):
    """Record Re(c) > 0 for the exponential factors exp(-c x^k + ...) that make the integral converge at an
    infinite endpoint (the boundary terms were decided at the sample)."""
    if not (isinf(prob.a) or isinf(prob.b)):
        return
    for e in calls(f, ("exp",)):
        arg = expand(e.args[0])
        if not depends(arg, x):
            continue
        try:
            cs = pcoeffs(arg, x)
        except Exception:  # noqa: BLE001
            continue
        k = max(cs)
        if k >= 1 and api.free_symbols(cs[k]) & prob.params:
            prob.sign(api.re(-cs[k]))


def _square_roots_at_sample(prob, v):
    """sqrt(p^2) -> p sign(p at the sample) for parameter polynomials p (the condition is recorded)."""
    from .definite import rewrite

    def fn(n):
        if n.kind == "call" and n.name in ("besselI", "besselJ") and len(n.args) == 2:
            from .definite import intvalue
            nu = intvalue(n.args[0])
            arg = n.args[1]
            if nu is not None and arg.kind == "mul" and str(arg).startswith("-"):
                # I_nu(-z) = (-1)^nu I_nu(z), J_nu(-z) = (-1)^nu J_nu(z) for integer nu
                return (-1) ** (nu % 2) * getattr(api, n.name)(n.args[0], -arg)
            return n
        if n.kind == "pow" and api.free_symbols(n.args[0]) & prob.params:
            from .definite import ratvalue
            q = ratvalue(n.args[1])
            if q is None or q.denominator != 2:
                return n
            fac = api.factor(n.args[0])
            if fac.kind == "pow" and fac.args[1] == 2:
                p = fac.args[0]
                try:
                    sg = prob.sign(p)
                except Exception:  # noqa: BLE001
                    return n
                return (sg * p) ** q.numerator if sg else n
        return n
    return simp(rewrite(v, fn))


_LAST_HOLONOMIC: dict = {}


def holonomicODE(f, x, a, b, t, assume=None):
    """{"operator", "inhomogeneity", "certificate", "equation"} of int_a^b f dx for a holonomic integrand (see
    holonomicTelescoping), or None."""
    f = api._as_expr(f)
    ct = holonomicTelescoping(f, x, t)
    if ct is None:
        return None
    cs, Q = ct
    from .calculus import _assumption_sample, _sample_values
    syms = set(api.free_symbols(f)) - {x}
    sample = _assumption_sample(assume, syms) if assume is not None else _sample_values(sum(syms, number(0)))
    try:
        h = simp(_boundary(Q, x, b, "-", sample) - _boundary(Q, x, a, "+", sample))
    except (WolfSymbError, ValueError):
        return None
    y = api.function("y", 1)
    eq = sum((c * diff(y(t), t, j) if j else c * y(t) for j, c in enumerate(cs)), number(0)) - h
    return {"operator": cs, "inhomogeneity": h, "certificate": Q, "equation": eq}
