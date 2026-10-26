"""Integrals of Bessel and elliptic kernels (integration plan D3, gap 10).

- ``mellinroute`` (a definite-integration route): Mellin transforms over (0, oo) of one Bessel function K, J, Y of
  a positive multiple of x times a power of x, and of products K_mu K_nu, J_mu J_nu of equal arguments, with the
  convergence conditions (G&R 6.561, 6.576.4, 6.574.2):

      int_0^oo x^(mu-1) K_nu(a x) dx = 2^(mu-2) a^(-mu) Gamma((mu - nu)/2) Gamma((mu + nu)/2),  Re mu > |Re nu|.

- ``holonomicAntiderivative(f, x)``: an antiderivative q . F of f = P(x) g(x), g a product of hyperexponential
  and second-order special factors (the holonomic system of ``telescoping.holonomicSystem``), by an ansatz
  q' + q A = P e_0 with q rational (denominator from A, numerator degree increasing): the antiderivatives that
  stay in the module of g and its derivatives. int K(m) dm = 2 (E - (1 - m) K), int x J0 = x J1,
  int x K0(x) = -x K1(x), ... ; None when there is none (int J0 needs Struve functions). The result is
  checked numerically against f at several points.
"""

from __future__ import annotations

from . import api
from .api import diff, expand, number, rational, substitute, together
from .definite import (NotApplicable, Refused, calls, depends, factors, intvalue, isinf, isrational, numval, ratvalue,
                       simp, terms)
from .errors import WolfSymbError

__all__ = ["holonomicAntiderivative", "mellinIntegral", "mellinroute"]


# ---------------------------------------------------------------------------------------------- Mellin

def _split_power(f, x):
    """(coefficient free of x, exponent s of x, remaining factors) of a product f."""
    coeff, s, rest = number(1), number(0), []
    for fac in factors(f):
        if not depends(fac, x):
            coeff = coeff * fac
        elif fac == x:
            s = s + 1
        elif fac.kind == "pow" and fac.args[0] == x and not depends(fac.args[1], x):
            s = s + fac.args[1]
        else:
            rest.append(fac)
    return coeff, s, rest


def _scale_arg(arg, x):
    """a with arg = a x (a free of x), else None."""
    if not depends(arg, x):
        return None
    q = together(arg / x)
    return None if depends(q, x) else q


def _bessel(fac, x):
    """(name, nu, a) for fac = bessel(nu, a x) with nu free of x, else None."""
    if fac.kind == "call" and fac.name in ("besselK", "besselJ", "besselY") and len(fac.args) == 2:
        nu, arg = fac.args
        a = _scale_arg(arg, x)
        if a is not None and not depends(nu, x):
            return fac.name, nu, a
    return None


def mellinroute(prob):
    """int_0^oo c x^s B(a x) dx for one Bessel K, J, Y, or a product of two of the same kind and argument."""
    f, x = prob.f, prob.x
    if not (prob.a == 0 and isinf(prob.b) and str(prob.b) == "oo"):
        return None
    coeff, s, rest = _split_power(f, x)
    expanded = []
    for r_ in rest:
        if r_.kind == "pow" and intvalue(r_.args[1]) == 2 and _bessel(r_.args[0], x) is not None:
            expanded += [r_.args[0], r_.args[0]]                  # K_nu(a x)^2
        else:
            expanded.append(r_)
    bs = [_bessel(r_, x) for r_ in expanded]
    if not bs or any(b is None for b in bs) or len(bs) > 2:
        return None
    from .hypergeom.special import _gamma as gamma         # exact at half-integers (sqrt(pi) multiples)
    mu = s + 1                                     # x^(mu - 1)
    a = bs[0][2]
    if any(b[2] != a for b in bs):
        return None
    sg = prob.sign(a)
    if sg <= 0:
        raise Refused("the argument of the Bessel function must be positive")
    two = number(2)
    if len(bs) == 1:
        name, nu, _ = bs[0]
        if name == "besselK":
            val = two ** (mu - 2) * a ** (-mu) * gamma((mu - nu) / 2) * gamma((mu + nu) / 2)
            _need(prob, api.modulus(nu) - mu, 0)                        # Re mu > |Re nu|
        elif name == "besselJ":
            val = two ** (mu - 1) * a ** (-mu) * gamma((nu + mu) / 2) / gamma((nu - mu) / 2 + 1)
            _need(prob, -nu - mu, 0)                                # -Re nu < Re mu < 3/2
            _need(prob, mu - rational(3, 2), 0, upper=True)
        else:
            val = -two ** (mu - 1) / (api.pi * a ** mu) * gamma((mu + nu) / 2) * gamma((mu - nu) / 2) \
                * api.cos((mu - nu) * api.pi / 2)
            _need(prob, api.modulus(nu) - mu, 0)
            _need(prob, mu - rational(3, 2), 0, upper=True)
        return coeff * val
    (n1, m1, _), (n2, m2, _) = bs
    if n1 != n2 or n1 == "besselY":
        return None
    lam = -s                                        # x^(-lambda)
    if n1 == "besselK":
        # G&R 6.576.4 with a = b: 2^(-2-lambda) a^(lambda-1) / Gamma(1 - lambda) prod Gamma((1 - lambda +- m1 +- m2)/2)
        val = two ** (-2 - lam) * a ** (lam - 1) / gamma(1 - lam)
        for e1 in (1, -1):
            for e2 in (1, -1):
                val = val * gamma((1 - lam + e1 * m1 + e2 * m2) / 2)
        _need(prob, api.modulus(m1) + api.modulus(m2) - (1 - lam), 0)       # Re(1 - lambda) > |Re mu| + |Re nu|
        return coeff * val
    # J_m1 J_m2: G&R 6.574.2 with a = b: Gamma(lambda) Gamma((m1 + m2 - lambda + 1)/2) /
    #   (2^lambda a^(1-lambda) Gamma((m2 - m1 + lambda + 1)/2) Gamma((m1 + m2 + lambda + 1)/2) Gamma((m1 - m2 + lambda + 1)/2))
    val = gamma(lam) * gamma((m1 + m2 - lam + 1) / 2) * two ** (-lam) * a ** (lam - 1) / (
        gamma((m2 - m1 + lam + 1) / 2) * gamma((m1 + m2 + lam + 1) / 2) * gamma((m1 - m2 + lam + 1) / 2))
    _need(prob, -(m1 + m2) - 1 + lam, 0)                                # Re(m1 + m2 + 1 - lambda) > 0
    _need(prob, -lam, 0)                                                # Re lambda > 0
    return coeff * val


def mellinIntegral(f, x, assume=None):
    """int_0^oo f dx for f = c x^s B(a x) or c x^s B1(a x) B2(a x) (see the module docstring): the closed form of the
    Mellin table (unverified; ``integrate`` verifies it), or None."""
    from .definite import Problem
    prob = Problem(api._as_expr(f), x, number(0), api.oo, assume)
    return mellinroute(prob)


def _need(prob, e, bound, upper=False):
    """Record the condition e < bound (e free of x); refuse when it fails at the sample."""
    e = simp(e)
    v = numval(e, prob.sample)
    if abs(v.imag) > 1e-12:
        raise Refused("complex parameters are not handled by the Mellin route")
    if not v.real < bound:
        raise Refused(f"the integral diverges: {e} < {bound} fails at the sample")
    if api.free_symbols(e) & prob.params:
        prob.conditions.append(api.lt(e, bound))


# ---------------------------------------------------------------------------------------------- antiderivatives

def _lcm_x(a, b, x):
    g = api.gcd_poly(a, b)
    return together(a * b / g)


def _xpart(d, x):
    out = number(1)
    for fac in factors(api.factor(d)):
        if depends(fac, x):
            out = out * fac
    return out


def _split_rational(f, x):
    """[(rest, P)] with f = sum P(x) rest, P a rational function of x, rest free of rational x-dependence."""
    groups = {}
    for t in terms(expand(f)):
        rat, rest = number(1), number(1)
        for fac in factors(t):
            if isrational(fac, x):
                rat = rat * fac
            else:
                rest = rest * fac
        groups.setdefault(rest, number(0))
        groups[rest] = groups[rest] + rat
    return [(rest, together(P)) for rest, P in groups.items()]


def holonomicAntiderivative(f, x, maxdegree: int = 8):
    """An antiderivative of f in the module of the special factors of f and their derivatives (see the module
    docstring), or None."""
    from .algebra import solve_linear
    from .telescoping import holonomicSystem, _second_order
    f, x = api._as_expr(f), api._as_expr(x)
    dummy = api.symbol("holoX")
    total = number(0)
    for rest, P in _split_rational(f, x):
        if not calls(rest):
            return None                              # no special factor: not this module's business
        sysm = holonomicSystem(rest, x, dummy)
        if sysm is None:
            return None
        F, A, _ = sysm
        n = len(F)
        den = number(1)
        for row in A:
            for e in row:
                den = _lcm_x(den, _xpart(api.fraction(e)[1], x), x)
        pn, pd = api.fraction(P)
        den = _lcm_x(den, _xpart(pd, x), x)
        degP = max(pcoeffs_deg(pn, x), 0)
        dd = pcoeffs_deg(den, x)
        found = None
        for deg in range(0, maxdegree + degP + dd + 1):
            qs = [[api.symbol(f"hax{b}x{k}") for k in range(deg + 1)] for b in range(n)]
            q = [together(sum((c * x ** k for k, c in enumerate(qs[b])), number(0)) / den) for b in range(n)]
            eqs = []
            for b in range(n):
                E = diff(q[b], x) + sum((q[a] * A[a][b] for a in range(n)), number(0)) - (P if b == 0 else number(0))
                num = api.fraction(together(E))[0]
                if num != 0:
                    cs = api.coefficients(expand(num), x) if depends(num, x) else {0: num}
                    eqs += list(cs.values())
            unknowns = [s for row in qs for s in row]
            try:
                sol = solve_linear(eqs, unknowns)
            except WolfSymbError:
                continue
            if not sol.consistent:
                continue
            zero = {s: number(0) for s in sol.free}
            cv = {s: simp(substitute(sol[s], zero)) if s in sol else number(0) for s in unknowns}
            Q = number(0)
            for b in range(n):
                coef = together(sum((cv[c] * x ** k for k, c in enumerate(qs[b])), number(0)) / den)
                Q = Q + simp(coef) * F[b]
            found = Q
            break
        if found is None:
            return None
        total = total + found
    return _checked(total, f, x)


def pcoeffs_deg(p, x) -> int:
    if not depends(p, x):
        return 0
    return max(api.coefficients(expand(p), x))


def _checked(F, f, x):
    """F if F' = f numerically at several points (parameters at default samples), else None."""
    from .calculus import _sample_values
    params = api.free_symbols(f) - {x}
    sample = _sample_values(sum(params, number(0))) if params else {}
    d = diff(F, x) - f
    for p in (rational(3, 10), rational(7, 5), rational(13, 4)):
        try:
            v = numval(d, {**sample, x: p}, 25)
        except Exception:  # noqa: BLE001
            return None
        if abs(v) > 1e-15:
            return None
    return F


# ---------------------------------------------------------------------------------------------- limits at 0

def _harmonic(m: int):
    from fractions import Fraction
    return sum((Fraction(1, j) for j in range(1, m + 1)), Fraction(0))


def _q(fr):
    return rational(fr.numerator, fr.denominator)


def bessel_series(name: str, n: int, u, terms: int = 5):
    """K_n(u) or Y_n(u) (integer n >= 0) near u = 0 as the explicit Frobenius series with log(u/2) (A&S 9.6.11,
    9.1.11), truncated after ``terms`` terms of each sum: exact up to O(u^(2 terms + n))."""
    from math import factorial
    half = u / 2
    lg = api.log(half)
    g = api.EulerGamma
    sq = (u * u) / 4
    # psi(k + 1) + psi(n + k + 1) = -2 gamma + H_k + H_(n+k)
    def psi_sum(k):
        return -2 * g + _q(_harmonic(k) + _harmonic(n + k))
    In = sum((half ** (2 * k + n) * rational(1, factorial(k) * factorial(n + k)) for k in range(terms)), number(0))
    if name == "besselK":
        fin = sum((rational(factorial(n - k - 1), factorial(k)) * (-sq) ** k for k in range(n)), number(0))
        head = half ** (-n) * fin / 2 if n else number(0)
        tail = (-1) ** n * half ** n / 2 * sum((psi_sum(k) * sq ** k * rational(1, factorial(k) * factorial(n + k))
                                               for k in range(terms)), number(0))
        return head + (-1) ** (n + 1) * lg * In + tail
    Jn = sum(((-1) ** k * half ** (2 * k + n) * rational(1, factorial(k) * factorial(n + k)) for k in range(terms)), number(0))
    fin = sum((rational(factorial(n - k - 1), factorial(k)) * sq ** k for k in range(n)), number(0))
    head = -half ** (-n) * fin / api.pi if n else number(0)
    tail = -half ** n / api.pi * sum((psi_sum(k) * (-sq) ** k * rational(1, factorial(k) * factorial(n + k))
                                      for k in range(terms)), number(0))
    return head + 2 * lg * Jn / api.pi + tail


def singular_at(F, x, point) -> bool:
    """F contains K_n(u) or Y_n(u) (integer n >= 0) whose argument u(x) vanishes at ``point`` (a finite endpoint):
    substituting the endpoint would treat the pole or logarithm as a number."""
    for n in calls(F, ("besselK", "besselY")):
        if len(n.args) == 2 and depends(n.args[1], x) and intvalue(n.args[0]) is not None and intvalue(n.args[0]) >= 0:
            try:
                if substitute(n.args[1], {x: point}) == 0:
                    return True
            except WolfSymbError:
                continue
    return False


def bessel_limit(F, x, point, side: str = "+"):
    """lim F as x -> point (finite) through the series of K_n, Y_n at their singular arguments; None when the
    limit is not decided (or infinite)."""
    from .definite import rewrite

    def fn(n):
        if n.kind == "call" and n.name in ("besselK", "besselY") and len(n.args) == 2 and depends(n.args[1], x):
            k = intvalue(n.args[0])
            if k is not None and k >= 0:
                try:
                    zero = substitute(n.args[1], {x: point}) == 0
                except WolfSymbError:
                    zero = False
                if zero:
                    return bessel_series(n.name, k, n.args[1])
        return n
    G = rewrite(F, fn)
    v = api.limit(expand(G), x, point, side)
    return v if isinstance(v, api.Expr) and "Unknown" not in str(v) and "oo" not in str(v) and "zoo" not in str(v) \
        and "Indeterminate" not in str(v) else None


def has_singular_node(e) -> bool:
    """e contains K_nu(0), Y_nu(0) or log(0) (an infinite value standing as a node)."""
    for n in calls(e, ("besselK", "besselY", "log")):
        if n.name == "log" and n.args and n.args[0] == 0:
            return True
        if n.name != "log" and len(n.args) == 2 and n.args[1] == 0:
            return True
    return False
