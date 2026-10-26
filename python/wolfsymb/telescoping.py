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
    for l, r, _ in _relations(prob.assume):
        try:
            d = complex(api.evaluate(substitute(r - l, {t: p0}), backend="arb", digits=15))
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
    for j in range(order):
        try:
            v = prob.recurse(substitute(g, {t: t0}), prob.x, prob.a, prob.b)
        except (WolfSymbError, ValueError, ZeroDivisionError):
            return None
        v = unwrap(v, {})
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
    for c in consts:
        phi = diff(sol, c)
        try:
            v4, v40 = abs(numval(phi, {t: number(4)})), abs(numval(phi, {t: number(40)}))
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
    return None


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
    """D3 route: one parameter t, limits free of t."""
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
