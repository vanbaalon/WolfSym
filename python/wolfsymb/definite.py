"""Definite integrals beyond antiderivatives (integration plan P8).

``integrate_definite(f, x, a, b, assume)`` is called by ``integrate(f, x, a, b)`` after the Gaussian and
elliptic routes. It tries:

1. Before the antiderivative route:
   - D4 contour integration (``wolfsymb.residues``): rational functions over the real line, rational
     functions times cos(k x), sin(k x), exp(I k x) (Jordan's lemma; poles on the axis by indented contours,
     principal values flagged with W_PRINCIPAL), rational functions of sin and cos over a period
     (z = exp(I theta)), the keyhole contour for x^(a - 1) R(x) and R(x) log(x)^n over (0, oo);
   - moments of the complete elliptic integrals (``wolfsymb.telescoping.ellipticMoment``);
   - D2 hyperlogarithms (``wolfsymb.hyperint``) for parameter-free integrands: rational functions times
     logarithms and polylogarithms over [0, 1], [a, b] or [0, oo) when they are linearly reducible; values
     exactly in multiple zeta values and alternating sums (reduced to the Data Mine basis), Dirichlet beta
     values, dilogarithms and G(...; 1).
2. The antiderivative route (``integrate`` itself, with this hook skipped).
3. When it fails: D2 for parametric integrands, D3 creative telescoping (Almkvist-Zeilberger) and
   differentiation under the integral sign (``wolfsymb.telescoping``), Gamma-function and shifted Gaussian
   integrals.
4. D5, for integrals without parameters: the value to about 100 digits, an integer relation over a basis of
   constants at 50 digits, returned only when it agrees to 80 digits, with the message W_IDENTIFIED (trust
   "identified (numerical)").

Every value is compared with the numerical integral at sample values of the parameters (certified Arb
quadrature; mpmath for oscillatory tails and logarithmic endpoint singularities) before it is returned.
``lastMethod()`` describes the last result (method, trust, principal value).

Catalan's constant G is the kernel constant ``Catalan`` (``catalan()``); polygamma(1, 1/4) and polygamma(1, 3/4)
in results are written through it (pi^2 +- 8 Catalan).
"""

from __future__ import annotations

import contextvars
import math
from fractions import Fraction

from . import api
from ._core import Expr
from .api import (I, coefficients, diff, evaluate, expand, factor, fraction, free_symbols, number, pi,
                  rational, replace, simplify, sqrt, substitute, together)
from .errors import UnsupportedDomainError, WolfSymbError

__all__ = ["integrate_definite", "identifyIntegral", "catalan", "dirichletBeta", "lastMethod"]

_ACTIVE: contextvars.ContextVar = contextvars.ContextVar("wolfsymb_definite_active", default=frozenset())
_LAST: dict = {}


class NotApplicable(Exception):
    """A route does not apply to the integral (internal). specificity: how much the reason says about the
    integral itself (0: the method's limits; 2: a precondition of the integral; 3: a proof of divergence); the
    most specific reason is reported when every method fails."""
    specificity = 0


class Refused(NotApplicable):
    """A route refuses the integral for a reason about the integral (a condition that fails)."""
    specificity = 2


class Divergent(Refused):
    """A route has shown that the integral diverges."""
    specificity = 3


# ---------------------------------------------------------------------------------------------- constants


def catalan() -> Expr:
    """Catalan's constant G = beta(2) = 0.9159655941... (the kernel constant Catalan)."""
    return api.Catalan


def dirichletBeta(n: int) -> Expr:
    """beta(n) = sum_k (-1)^k/(2k + 1)^n for an integer n >= 1: a rational multiple of pi^n for odd n (Euler
    numbers), polygamma values at 1/4 for even n (beta(2) = Catalan's constant)."""
    n = int(n)
    if n < 1:
        raise ValueError("dirichletBeta: n >= 1")
    if n == 2:
        return catalan()
    if n % 2:
        # beta(2m + 1) = (-1)^m E_(2m) pi^(2m + 1) / (4^(m + 1) (2m)!)
        m = (n - 1) // 2
        return rational((-1) ** m * _euler_number(2 * m), 4 ** (m + 1) * math.factorial(2 * m)) * pi ** n
    # zeta(n, 1/4) = (-1)^n psi^(n-1)(1/4) / (n-1)!, zeta(n, 1/4) + zeta(n, 3/4) = (4^n - 2^n) zeta(n)
    hz = api.polygamma(n - 1, rational(1, 4)) * rational((-1) ** n, math.factorial(n - 1))
    return (2 * hz - (4 ** n - 2 ** n) * _zeta_even(n)) / 4 ** n


def _euler_number(n: int) -> int:
    """Euler numbers E_n (E_0 = 1, E_2 = -1, E_4 = 5, ...)."""
    if n % 2:
        return 0
    E = [0] * (n + 1)
    E[0] = 1
    for k in range(2, n + 1, 2):
        E[k] = -sum(math.comb(k, j) * E[j] for j in range(0, k, 2))
    return E[n]


def _zeta_even(n: int) -> Expr:
    """zeta(n) for even n as a rational multiple of pi^n (Bernoulli numbers)."""
    B = _bernoulli(n)
    return rational(abs(B.numerator) * 2 ** (n - 1), B.denominator * math.factorial(n)) * pi ** n


def _bernoulli(n: int) -> Fraction:
    A = [Fraction(0)] * (n + 1)
    for m in range(n + 1):
        A[m] = Fraction(1, m + 1)
        for j in range(m, 0, -1):
            A[j - 1] = j * (A[j - 1] - A[j])
    return A[0]


def lastMethod() -> dict:
    """How the last definite integral was obtained by this module: {"method", "trust", "principal value",
    "conditions"}; empty when it came from another route (the antiderivative, Gaussian or elliptic one)."""
    return dict(_LAST)


# ---------------------------------------------------------------------------------------------- helpers


def isinf(v) -> bool:
    return not isinstance(v, Expr) and str(v) in ("oo", "-oo")


def depends(e, x) -> bool:
    return isinstance(e, Expr) and x in free_symbols(e)


def nodes(e):
    out, seen, stack = [], set(), [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        out.append(n)
        stack.extend(n.args)
    return out


def calls(e, names=None):
    return [n for n in nodes(e) if n.kind == "call" and (names is None or n.name in names)]


def terms(e):
    return list(e.args) if e.kind == "add" else [e]


def factors(e):
    return list(e.args) if e.kind == "mul" else [e]


def intvalue(e):
    """The Python int of an integer number expression, else None."""
    if not isinstance(e, Expr) or not e.is_number():
        return None
    try:
        v = e.to_python()
    except Exception:  # noqa: BLE001
        return None
    if isinstance(v, bool):
        return None
    if isinstance(v, int):
        return v
    if isinstance(v, Fraction) and v.denominator == 1:
        return int(v)
    return None


def ratvalue(e):
    """The Fraction of a rational number expression, else None."""
    if not isinstance(e, Expr) or not e.is_number():
        return None
    try:
        v = e.to_python()
    except Exception:  # noqa: BLE001
        return None
    if isinstance(v, (int, Fraction)) and not isinstance(v, bool):
        return Fraction(v)
    return None


def isrational(e, x) -> bool:
    """e is a rational function of x (constants may be anything free of x)."""
    if not depends(e, x):
        return True
    k = e.kind
    if k == "symbol":
        return e == x
    if k in ("add", "mul"):
        return all(isrational(t, x) for t in e.args)
    if k == "pow":
        return isrational(e.args[0], x) and intvalue(e.args[1]) is not None
    return False


def pcoeffs(p, x) -> dict:
    """{power: coefficient} of a polynomial in x."""
    return {k: v for k, v in coefficients(expand(p), x).items() if v != 0}


def numval(e, sample=None, digits: int = 20) -> complex:
    """A complex float of a constant expression (after substituting sample values)."""
    if sample:
        e = substitute(e, sample)
    return complex(evaluate(e, backend="arb", digits=digits))


def csqrt(c):
    """A square root of c (either branch): exact radicals for Gaussian rationals, squares taken out
    for symbolic c."""
    q = None
    if isinstance(c, Expr) and c.is_number():
        try:
            v = c.to_python()
        except Exception:  # noqa: BLE001
            v = None
        if isinstance(v, (int, Fraction)) and not isinstance(v, bool):
            q = (Fraction(v), Fraction(0))
        elif isinstance(v, complex) or v is None:
            re_, im_ = ratvalue(together(api.re(c))), ratvalue(together(api.im(c)))
            if re_ is not None and im_ is not None:
                q = (re_, im_)
    if q is not None:
        p_, s_ = q
        if s_ == 0:
            r = rational(abs(p_.numerator), abs(p_.denominator)) if p_ >= 0 else rational(-p_.numerator, p_.denominator)
            return sqrt(r) if p_ >= 0 else I * sqrt(r)
        mod = sqrt(rational((p_ * p_ + s_ * s_).numerator, (p_ * p_ + s_ * s_).denominator))
        P, S = rational(p_.numerator, p_.denominator), rational(s_.numerator, s_.denominator)
        re_part = sqrt(together((mod + P) / 2))
        im_part = sqrt(together((mod - P) / 2))
        return expand(re_part + (1 if s_ > 0 else -1) * I * im_part)
    from .calculus import _root
    try:
        f = factor(together(c))
        num, rest = number(1), number(1)
        for fac in factors(f):
            if fac.is_number():
                num = num * fac
            else:
                rest = rest * fac
        if num != 1 and rest != 1:
            return expand(csqrt(num) * _root(rest))
        return _root(c)
    except Exception:  # noqa: BLE001
        return sqrt(c)


def nthroots(c, n: int):
    """All n-th roots of c in radicals for n a power of 2, 3 or 6, else None."""
    if n == 1:
        return [c]
    if n % 2 == 0:
        half = nthroots(c, n // 2)
        if half is None:
            return None
        out = []
        for h in half:
            r = csqrt(h)
            out += [r, expand(-r)]
        return out
    if n == 3:
        v = ratvalue(c)
        if v is not None:
            r = (1 if v > 0 else -1) * rational(abs(v.numerator), v.denominator) ** rational(1, 3)
        else:
            r = c ** rational(1, 3)
        w = (-1 + I * sqrt(3)) / 2
        return [r, expand(r * w), expand(r * (-1 - I * sqrt(3)) / 2)]
    return None


def roots(p, x):
    """[(root, multiplicity)] of the polynomial p in x, in radicals (factors over Q(i) of degree <= 2,
    binomials and biquadratics), or None."""
    p = expand(p)
    if not depends(p, x):
        return []
    try:
        f = factor(p, gaussian=True)
    except Exception:  # noqa: BLE001
        f = factor(p)
    out = []
    for fac in factors(f):
        base, m = fac, 1
        if fac.kind == "pow" and intvalue(fac.args[1]) is not None:
            base, m = fac.args[0], intvalue(fac.args[1])
        if not depends(base, x):
            continue
        rs = _factor_roots(base, x)
        if rs is None:
            return None
        for r in rs:
            for i, (q, mq) in enumerate(out):
                if simp(r - q) == 0:
                    out[i] = (q, mq + m)
                    break
            else:
                out.append((simp(r), m))
    return out


def _factor_roots(base, x):
    cs = pcoeffs(base, x)
    d = max(cs)
    if d == 1:
        return [together(-cs.get(0, 0) / cs[1])]
    if d == 2:
        a2, a1, a0 = cs[2], cs.get(1, 0), cs.get(0, 0)
        disc = together(a1 ** 2 - 4 * a2 * a0)
        s = csqrt(disc)
        return [together((-a1 + s) / (2 * a2)), together((-a1 - s) / (2 * a2))]
    if set(cs) == {0, d}:
        rs = nthroots(together(-cs[0] / cs[d]), d)
        return rs
    if d % 2 == 0 and all(k % 2 == 0 for k in cs):
        y = api.symbol("ysqrq")
        sub = sum((c * y ** (k // 2) for k, c in cs.items()), number(0))
        inner = _factor_roots(sub, y) if max(pcoeffs(sub, y)) <= 2 else None
        if inner is None:
            inner_roots = roots(sub, y)
            if inner_roots is None:
                return None
            inner = [r for r, m in inner_roots for _ in range(m)]
        out = []
        for r in inner:
            s = csqrt(r)
            out += [s, expand(-s)]
        return out
    return None


def radsimp(e):
    """Rationalise denominators that contain square roots of numbers."""
    try:
        e = together(e)
        n, d = fraction(e)
        for _ in range(6):
            sq = [s for s in nodes(d) if s.kind == "pow" and s.args[0].is_number()
                  and ratvalue(s.args[1]) is not None and ratvalue(s.args[1]).denominator == 2]
            if not sq:
                break
            s = sq[0]
            if s.args[1] != rational(1, 2):
                s = s.args[0] ** rational(1, 2)
            conj = replace(d, s, -s)
            if conj == d:
                break
            n, d = expand(n * conj), expand(d * conj)
        return together(n / d)
    except Exception:  # noqa: BLE001
        return e


def _has_zeta(e) -> bool:
    return any(c.name in ("mzv", "zeta") for c in calls(e))


def simp(e):
    """A compact exact form of a constant or rational expression (smallest leaf count among simplify,
    rationalised denominators and zeta_reduce)."""
    if not isinstance(e, Expr):
        return e
    if any(c.name == "polygamma" for c in calls(e)):
        from .trig import exact_values
        e = exact_values(e)              # polygamma(1, 1/4) = pi^2 + 8 Catalan, polygamma(1, 3/4) = pi^2 - 8 Catalan
    try:                                 # W9-3: a value that expands to one product of atoms (pi log(2) / 8 from a
        ex = expand(e)                   # polynomial in I, pi, log 2) is final: the simplify search costs ~10 ms
        if _atomic_monomial(ex) and not _has_zeta(ex):
            return min((e, ex), key=lambda v: (api.leaf_count(v), len(str(v))))
    except Exception:  # noqa: BLE001
        pass
    cands = [e]
    for fn in (together, simplify, radsimp, lambda v: simplify(radsimp(v)), lambda v: expand(radsimp(v))):
        try:
            cands.append(fn(e))
        except Exception:  # noqa: BLE001
            pass
    if _has_zeta(e):
        try:
            z = api.zeta_reduce(expand(e))
            zc = [z]
            for fn in (simplify, radsimp):
                try:
                    zc.append(fn(z))
                except Exception:  # noqa: BLE001
                    pass
            cands = zc                       # the Data Mine basis is preferred over raw words
        except Exception:  # noqa: BLE001
            pass
    best = min(cands, key=lambda v: (api.leaf_count(v), len(str(v))))
    return best


def _atomic_monomial(e) -> bool:
    """e is a number or a product of numbers, symbols, constants and calls with rational arguments, with integer powers
    of those (rational powers of numbers): nothing a simplifier could combine further."""
    def atom(t):
        if t.kind in ("number", "symbol", "constant"):
            return True
        if t.kind == "call":
            return all(a.kind == "number" for a in t.args)
        if t.kind == "pow":
            b, q = t.args
            if q.kind != "number":
                return False
            if b.kind == "number":
                return True
            r = ratvalue(q)
            return r is not None and r.denominator == 1 and atom(b)
        return False
    return all(atom(t) for t in (e.args if e.kind == "mul" else (e,)))


def iszero(e, sample=None) -> bool:
    """Exact zero test with zeta_reduce, then a 40-digit numerical test at the sample."""
    try:
        if simp(e) == 0:
            return True
    except Exception:  # noqa: BLE001
        pass
    try:
        v = evaluate(substitute(e, sample) if sample else e, backend="arb", digits=40)
        return abs(complex(v)) < 1e-30
    except Exception:  # noqa: BLE001
        return False


def laurent(R, x, point, upto: int):
    """{power: coefficient} of the Laurent expansion of the rational function R about x = point
    (powers below or equal to upto)."""
    s = api.symbol("lsvarq")
    Rs = together(substitute(R, {x: point + s}))
    n, d = fraction(Rs)
    nc, dc = pcoeffs(n, s), pcoeffs(d, s)
    if not dc:
        raise ZeroDivisionError("laurent: zero denominator")
    v = min(dc)
    nv = min(nc) if nc else 0
    if not nc:
        return {}
    shift = nv - v
    N = max(0, upto - shift + 1)
    a = [nc.get(nv + k, number(0)) for k in range(N + 1)]
    b = [dc.get(v + k, number(0)) for k in range(N + 1)]
    q = []
    for k in range(N + 1):
        acc = a[k] - sum((b[j] * q[k - j] for j in range(1, k + 1)), number(0))
        q.append(together(acc / b[0]))
    return {shift + k: q[k] for k in range(N + 1) if shift + k <= upto}


def apartfull(R, x):
    """Full partial fractions of a rational function over its radical roots: (polynomial coefficients
    {j: c}, poles {root: {k: c}} for c/(x - root)^k), or None when a root is not found."""
    R = together(R)
    n, d = fraction(R)
    rts = roots(d, x)
    if rts is None:
        return None
    dc = pcoeffs(d, x)
    lc = dc[max(dc)]
    poles = {}
    for i, (r, m) in enumerate(rts):
        rest = lc
        for j, (q, mq) in enumerate(rts):
            if j != i:
                rest = rest * (x - q) ** mq
        h = n / rest
        ks = {}
        g = h
        fact = 1
        for j in range(m):
            if j:
                g = diff(g, x)
                fact *= j
            c = simp(substitute(g, {x: r}) / fact)
            if c != 0:
                ks[m - j] = c
        if ks:
            poles[r] = ks
    principal = sum((c / (x - r) ** k for r, ks in poles.items() for k, c in ks.items()), number(0))
    poly = together(R - principal)
    pn, pd = fraction(poly)
    if depends(pd, x):
        pd_c = pcoeffs(pd, x)
        if max(pd_c) > 0:
            # numerically small leftovers from radical arithmetic: simplify harder
            poly = simp(poly)
            pn, pd = fraction(together(poly))
            if depends(pd, x):
                return None
    pc = {k: simp(v / pd) for k, v in pcoeffs(pn, x).items()}
    return pc, poles


# ---------------------------------------------------------------------------------------------- numerics


_MP1 = {"exp": "exp", "log": "log", "sin": "sin", "cos": "cos", "tan": "tan", "sinh": "sinh", "cosh": "cosh",
        "tanh": "tanh", "asin": "asin", "acos": "acos", "atan": "atan", "asinh": "asinh", "acosh": "acosh",
        "atanh": "atanh", "erf": "erf", "erfc": "erfc", "Gamma": "gamma", "gamma": "gamma",
        "ellipticK": "ellipk", "abs": "fabs", "airyAi": "airyai", "airyBi": "airybi"}


def mpcallable(e, x):
    """A Python function t -> e(x = t) in mpmath (for numerical checks that Arb cannot certify)."""
    import mpmath as mp

    cache = {}

    def build(n):
        if n in cache:
            return cache[n]
        if not depends(n, x):
            v = evaluate(n, backend="arb", digits=max(30, mp.mp.dps + 5))
            c = mp.mpc(str(v.real), str(v.imag)) if float(v.imag) != 0 else mp.mpf(str(v.real))
            fn = lambda t, c=c: c  # noqa: E731
        elif n.kind == "symbol":
            fn = lambda t: t  # noqa: E731
        elif n.kind == "add":
            parts = [build(a) for a in n.args]
            fn = lambda t, parts=parts: mp.fsum(p(t) for p in parts)  # noqa: E731
        elif n.kind == "mul":
            parts = [build(a) for a in n.args]

            def fn(t, parts=parts):
                r = mp.mpf(1)
                for p in parts:
                    r *= p(t)
                return r
        elif n.kind == "pow":
            bse, ex = build(n.args[0]), build(n.args[1])
            k = intvalue(n.args[1])
            if k is not None:
                fn = lambda t, bse=bse, k=k: bse(t) ** k  # noqa: E731
            else:
                fn = lambda t, bse=bse, ex=ex: mp.power(bse(t), ex(t))  # noqa: E731
        elif n.kind == "call" and n.name in _MP1 and len(n.args) == 1:
            g, a0 = getattr(mp, _MP1[n.name]), build(n.args[0])
            fn = lambda t, g=g, a0=a0: g(a0(t))  # noqa: E731
        elif n.kind == "call" and n.name == "ellipticE" and len(n.args) == 1:
            a0 = build(n.args[0])
            fn = lambda t, a0=a0: mp.ellipe(a0(t))  # noqa: E731
        elif n.kind == "call" and n.name in ("hpl", "mpl", "PolyLog", "polyLog", "polygamma", "zeta",
                                              "besselJ", "besselK", "besselI", "besselY"):
            args = [build(a) for a in n.args]
            name = n.name

            def fn(t, args=args, name=name):
                vals = [a(t) for a in args]
                if name == "PolyLog" or name == "polyLog":
                    return mp.polylog(int(vals[0]), vals[1])
                if name == "polygamma":
                    return mp.psi(int(vals[0]), vals[1])
                if name == "zeta":
                    return mp.zeta(vals[0])
                if name in ("besselJ", "besselK", "besselI", "besselY"):
                    return {"besselJ": mp.besselj, "besselK": mp.besselk, "besselI": mp.besseli,
                            "besselY": mp.bessely}[name](vals[0], vals[1])
                from . import polylog as pl
                y = vals[0]
                yy = complex(y)
                if name == "hpl":
                    return mp.mpmathify(pl.hpl([int(v) for v in vals[1:]], yy, digits=20, output="complex"))
                return mp.mpmathify(pl.G([complex(v) for v in vals[1:]], yy, digits=20, output="complex"))
        else:
            raise UnsupportedDomainError(f"mpcallable: no mpmath counterpart for {n}")
        cache[n] = fn
        return fn

    return build(e)


def _frequencies(f, x):
    """The |k| of sin(k x + c), cos(k x + c), exp(I k x + c) factors (numbers), or []."""
    out = []
    for c in calls(f, ("sin", "cos", "exp")):
        arg = c.args[0]
        if not depends(arg, x):
            continue
        try:
            k = together(diff(arg, x))
            if depends(k, x):
                continue
            kv = numval(k)
            w = abs(kv.imag) if c.name == "exp" else abs(kv.real)
            if c.name == "exp" and abs(kv.real) > 1e-12:
                continue
            if w > 0:
                out.append(w)
        except Exception:  # noqa: BLE001
            continue
    return out


def _bessel_frequencies(f, x):
    """The k > 0 of the factors J_nu(k x + c), Y_nu(k x + c) (numbers): their zeros are about pi/k apart."""
    out = []
    for c in calls(f, ("besselJ", "besselY")):
        if len(c.args) != 2 or not depends(c.args[1], x):
            continue
        try:
            k = together(diff(c.args[1], x))
            if not depends(k, x) and abs(numval(k).real) > 0:
                out.append(abs(numval(k).real))
        except Exception:  # noqa: BLE001
            continue
    return out


def mpintegral(f, x, a, b, dps: int = 20):
    """A non-certified numerical integral (mpmath tanh-sinh; quadosc for oscillatory infinite tails)."""
    import mpmath as mp

    with mp.workdps(dps + 10):
        fn = mpcallable(f, x)
        lo = -mp.inf if (isinf(a) and str(a) == "-oo") else (mp.inf if isinf(a) else mp.mpmathify(numval(a)))
        hi = mp.inf if (isinf(b) and str(b) == "oo") else (-mp.inf if isinf(b) else mp.mpmathify(numval(b)))
        if isinstance(lo, mp.mpc) and lo.imag == 0:
            lo = lo.real
        if isinstance(hi, mp.mpc) and hi.imag == 0:
            hi = hi.real
        freqs = _frequencies(f, x)
        if freqs and (mp.isinf(lo) or mp.isinf(hi)):
            v = _oscillatory(f, x, lo, hi, dps)
            if v is not None:
                return v
        if freqs and (mp.isinf(lo) or mp.isinf(hi)):
            om = min(freqs)
            parts = []
            if mp.isinf(lo) and mp.isinf(hi):
                parts.append(mp.quadosc(lambda t: fn(t) + fn(-t), [0, mp.inf], omega=om))
            elif mp.isinf(hi):
                parts.append(mp.quadosc(fn, [lo, mp.inf], omega=om))
            else:
                parts.append(mp.quadosc(lambda t: fn(-t), [-hi, mp.inf], omega=om))
            v = mp.fsum(parts)
        else:
            v = mp.quad(_safe(fn), [lo, hi] if not (mp.isinf(lo) or mp.isinf(hi)) else
                        ([lo, 0, hi] if (mp.isinf(lo) and mp.isinf(hi)) else [lo, hi]))
        return complex(v)


def rewrite(e, fn):
    """Bottom-up rewrite of an expression: fn(node with rewritten children) -> node."""
    memo = {}

    def go(n):
        if n in memo:
            return memo[n]
        m = n
        if n.args:
            new = [go(a) for a in n.args]
            if any(p != q for p, q in zip(new, n.args)):
                m = api.rebuild(n, new)
        r = fn(m)
        memo[n] = r
        return r

    return go(e)


_LI_NAMES = ("PolyLog", "polyLog", "polylog", "Li2", "Li3")


def evaluable(e):
    """e with polylogarithm heads written as hpl (which Arb evaluates): PolyLog(n, z) = hpl(z, 0, ..., 0, 1)."""
    def fn(n):
        if n.kind == "call" and n.name in _LI_NAMES:
            if n.name in ("Li2", "Li3"):
                k, z = int(n.name[2]), n.args[0]
            else:
                k, z = intvalue(n.args[0]), n.args[1]
            if k is not None and k >= 1:
                return api.hpl(z, *([0] * (k - 1) + [1]))
        return n
    return rewrite(e, fn) if calls(e, _LI_NAMES) else e


def _safe(fn):
    """fn, evaluated next to t where it divides by zero (removable singularities hit by a node)."""
    import mpmath as mp

    def g(t):
        try:
            return fn(t)
        except ZeroDivisionError:
            e = mp.mpf(10) ** (-mp.mp.dps // 2)
            return (fn(t + e) + fn(t - e)) / 2
    return g


def _rational_poles(R, x):
    """Numerical poles (mpmath complex) of a rational function R of x with numeric coefficients, else None."""
    import mpmath as mp
    try:
        num, den = fraction(together(R))
        if depends(num, x) is False and depends(den, x) is False:
            return None
        cn, cd = coefficients(expand(num), [x]), coefficients(expand(den), [x])
        if not cd or any(k[0] < 0 for k in cd) or any(k[0] < 0 for k in cn):
            return None
        dn, dd = max(k[0] for k in cn), max(k[0] for k in cd)
        if dn > dd or dd < 1:
            return None
        coeffs = [numval(cd.get((j,), number(0))) for j in range(dd, -1, -1)]
        return list(mp.polyroots([mp.mpc(c.real, c.imag) for c in coeffs], maxsteps=200, extraprec=60))
    except Exception:  # noqa: BLE001
        return None


def _fast_tail(Rt, poles, kappa, start, mp):
    """Integral of Rt(t) exp(i kappa t) over [start, oo) with Rt rational and decaying (Jordan), by rotating the
    contour to t = start +- i s (exponential decay, a few quadrature nodes) when Rt has no pole in the quarter plane
    swept (Re t > start on the side of the rotation); None when it does or the poles are unknown. Replaces mpmath's
    quadosc (Levin extrapolation over ~60 quadratures) for undamped Fourier tails: 0.2 s -> ~5 ms."""
    if poles is None or kappa == 0:
        return None
    up = kappa > 0
    eps = mp.mpf(10) ** -12
    for p in poles:
        in_sector = (p.imag > -eps) if up else (p.imag < eps)       # on the axis or on the rotation side
        if p.real >= start - eps and in_sector:
            return None
    sg = 1 if up else -1
    ph = mp.expj(kappa * start)

    def h(s):
        t = start + sg * 1j * s
        return Rt(t) * mp.exp(-abs(kappa) * s)
    return sg * 1j * ph * mp.quad(h, [0, 1, 5, mp.inf])


def _oscillatory(f, x, lo, hi, dps):
    """sum R_k(x) exp(I k x) over an infinite interval: the core [-L, L] (or [lo, L]) by quadrature of f,
    each tail component by mpmath.quadosc (k != 0) or quad (k = 0)."""
    import mpmath as mp

    from .residues import fourierParts
    parts = fourierParts(f, x)
    if not parts:
        return None
    L = mp.mpf(12)
    a0 = -L if mp.isinf(lo) else lo
    b0 = L if mp.isinf(hi) else hi
    if a0 >= b0:
        return None
    nodes_ = [a0] + [a0 + (b0 - a0) * (j + mp.mpf("0.0137")) / 12 for j in range(1, 12)] + [b0]
    core = complex(mp.quad(_safe(mpcallable(f, x)), nodes_))
    tail = mp.mpf(0)
    for k, R in parts.items():
        g = mpcallable(R * api.exp(I * k * x), x)
        kv = abs(numval(k))
        Rf = mpcallable(R, x) if kv != 0 else None
        poles = _rational_poles(R, x) if kv != 0 else None
        for side in ([1] if not mp.isinf(lo) else ([-1] if not mp.isinf(hi) else [1, -1])):
            if side == 1:
                h, start = g, b0
            else:
                h, start = (lambda t, g=g: g(-t)), -a0
            if kv != 0 and poles is not None:
                kap = numval(k).real * side                       # exp(I k x) = exp(I kap t) with t = side * x
                fast = _fast_tail((lambda t, Rf=Rf, side=side: Rf(side * t)), [side * p for p in poles], kap, start, mp)
                if fast is not None:
                    tail += fast
                    continue
            if kv == 0:
                tail += mp.quad(h, [start, mp.inf])
            else:
                tail += mp.quadosc(h, [start, mp.inf], omega=kv)
    return core + complex(tail)


def _damped(f, x) -> bool:
    """f has an exponential factor exp(c x + ...) with Re c != 0 or a K_nu(k x) (Arb handles such tails)."""
    if any(depends(c, x) for c in calls(f, ("besselK",))):
        return True
    for c in calls(f, ("exp",)):
        arg = c.args[0]
        if not depends(arg, x):
            continue
        try:
            k = together(diff(arg, x))
            if depends(k, x):
                return True                      # exp(-x^2) and the like
            if abs(numval(k).real) > 1e-12:
                return True
        except Exception:  # noqa: BLE001
            continue
    return False


def numeric(f, x, a, b, digits: int = 20):
    """(value, tolerance, certified) of the numerical integral: Arb first, mpmath when Arb fails."""
    from .integration import integrate_numeric
    f = evaluable(f)
    if isinf(b) and str(b) == "oo" and not isinf(a) and not _damped(f, x):
        bf = _bessel_frequencies(f, x)
        if bf:                                  # J_nu(k x), Y_nu(k x): mpmath's quadosc on the half line
            try:
                import mpmath as mp
                with mp.workdps(max(15, digits - 5)):
                    v = complex(mp.quadosc(mpcallable(f, x), [mp.mpf(numval(a).real), mp.inf], omega=min(bf)))
                if v == v:
                    return v, 1e-6 * max(1.0, abs(v)), False        # slowly decaying Bessel tails: quadosc to ~7 digits
            except Exception:  # noqa: BLE001
                pass
    if (isinf(a) or isinf(b)) and _frequencies(f, x) and not _damped(f, x):
        try:
            import mpmath as mp
            with mp.workdps(max(15, digits - 5)):
                lo = -mp.inf if (isinf(a) and str(a) == "-oo") else mp.mpf(numval(a).real) if not isinf(a) else mp.inf
                hi = mp.inf if (isinf(b) and str(b) == "oo") else mp.mpf(numval(b).real) if not isinf(b) else -mp.inf
                v = _oscillatory(f, x, lo, hi, max(15, digits - 5))
            if v is not None and v == v:
                return v, 1e-9 * max(1.0, abs(v)), False
        except Exception:  # noqa: BLE001
            pass
    try:
        r = integrate_numeric(f, x, a, b, digits)
        v = complex(r)
        return v, 1e-12 * max(1.0, abs(v)) + 10 * r.radius, bool(getattr(r, "certified", True))
    except (WolfSymbError, ValueError, ZeroDivisionError, OverflowError, RecursionError):
        pass
    v = mpintegral(f, x, a, b, digits)
    if v != v:  # NaN
        raise UnsupportedDomainError("numeric: NaN")
    return v, 1e-9 * max(1.0, abs(v)), False


def verify(value, f, x, a, b, sample=None, pvpoles=None) -> bool:
    """value agrees with the numerical integral of f (parameters at sample). pvpoles: [(pole, residue)] of
    a principal value; the integrand is then regularised by subtracting c/((x - p)(1 + (x - p)^2)), whose
    principal value vanishes."""
    sample = dict(sample or {})
    sample.pop(x, None)
    try:
        fv = substitute(f, sample) if sample else f
        if pvpoles:
            for p, c in pvpoles:
                pp, cc = (substitute(p, sample), substitute(c, sample)) if sample else (p, c)
                fv = fv - cc / ((x - pp) * (1 + (x - pp) ** 2))
        av = a if isinf(a) else (substitute(a, sample) if sample else a)
        bv = b if isinf(b) else (substitute(b, sample) if sample else b)
        num, tol, _ = numeric(fv, x, av, bv, 20)
        got = numval(evaluable(value), sample, 20)
    except Exception:  # noqa: BLE001
        return False
    return abs(got - num) <= tol


# ---------------------------------------------------------------------------------------------- problem


class Problem:
    """An integral with its parameters and a sample point of the parameters."""

    def __init__(self, f, x, a, b, assume):
        from .calculus import _assumption_sample, _limit_symbols, _sample_values
        self.f, self.x, self.a, self.b, self.assume = f, x, a, b, assume
        self.params = _limit_symbols(f, x, a, b)
        if self.params and assume is not None:
            self.sample = _assumption_sample(assume, self.params)
        elif self.params:
            self.sample = _sample_values(sum(self.params, rational(0, 1)))
        else:
            self.sample = {}
        self.conditions = []        # region conditions taken from the sample (when no assumption)
        self.pv = None              # [(pole, residue)] for a principal value
        self.method = ""
        self.trust = "verified (numerical check)"
        self.refusals = []          # (specificity, route, reason) of the routes that refused

    def sign(self, e) -> int:
        """The sign of the real constant e at the sample, recording the condition."""
        v = numval(e, self.sample)
        if abs(v.imag) > 1e-12 * max(1.0, abs(v)):
            raise NotApplicable("sign of a non-real quantity")
        if abs(v.real) < 1e-14:
            return 0
        s = 1 if v.real > 0 else -1
        if free_symbols(e) & self.params:
            self.conditions.append(api.lt(0, s * e))
        return s

    def recurse(self, f, x, a, b, assume=None):
        """integrate(f, x, a, b) (the full integrator; may raise)."""
        from .calculus import integrate
        return integrate(f, x, a, b, assume=assume)


# ---------------------------------------------------------------------------------------------- entry


def integrate_definite(f, x, a, b, assume=None):
    """The definite integral of f over (a, b) by contour integration, hyperlogarithms, parametric methods
    or (last) numerical identification; None when no method applies (the caller continues)."""
    from .assumptions import current_assumptions
    key = (f, x, str(a), str(b), str(assume), current_assumptions().fingerprint)
    active = _ACTIVE.get()
    if key in active:
        return None
    if not active:
        _LAST.clear()
    tok = _ACTIVE.set(active | {key})
    try:
        return _integrate(f, x, a, b, assume)
    finally:
        _ACTIVE.reset(tok)


def _routes():
    """(early routes, tried before the antiderivative route; late routes, tried after it failed)."""
    from . import hyperint, residues, telescoping

    def hyper_early(prob):
        return None if prob.params else hyperint.route(prob)

    def hyper_late(prob):
        return hyperint.route(prob) if prob.params else None

    def rational_antiderivative(prob):
        # W9-3: a rational integrand without parameters: the C++ Lazard-Rioboo-Trager antiderivative (real,
        # continuous: logarithms and arctangents of polynomials) at the endpoints is 2-100x cheaper than summing
        # residues with nested radicals (x^2/(x^6 + 2) over R: 400 ms -> 3 ms); a pole inside the interval makes the
        # antiderivative route refuse and the residue route (principal values) takes over
        from .calculus import _is_rational
        if prob.params or not _is_rational(prob.f, prob.x):
            return None
        value = prob.recurse(prob.f, prob.x, prob.a, prob.b, prob.assume)
        prob.preverified = True                 # compared with the numerical integral there (calculus._verified)
        return value

    from . import besselint
    early = [("dilogarithm", _dilog_route), ("binomial (Euler)", _binomial_route),
             ("rational antiderivative", rational_antiderivative),
             ("residues", residues.route), ("elliptic moments", telescoping.ellipticroute),
             ("Mellin transforms (Bessel)", besselint.mellinroute), ("hyperlogarithms", hyper_early)]
    late = [("hyperlogarithms", hyper_late), ("creative telescoping", telescoping.route),
            ("Euler integrals", residues.eulerroute)]
    try:                                  # HG-11: Euler / Laplace / G&R 3.197 integrals with 2F1, 1F1, U
        from .hypergeom.recognize import definite_route as hypergeometric_route
        late.append(("hypergeometric (Euler, Laplace)", hypergeometric_route))
    except ImportError:
        pass
    return early, late


def _dilog_route(prob):
    """W9-3: c log(A + B x) / (C + D x) over a finite interval (rational A..D, AD != BC) in closed form. With t = C + D x
    and K = (AD - BC) / D one has A + B x = K (1 + lambda t), lambda = B / (AD - BC), so for K > 0 and A + B x > 0 on the
    interval (Lewin, Polylogarithms and Associated Functions, 1981, 1.2; G&R 2.728)
        int log(A + B x) / (C + D x) dx = (log K log|t| - Li2(1 - (A + B x) / K)) / D,
    continuous where t != 0, with real Li2 (argument <= 1). An endpoint with t = 0 needs log K = 0 (else divergent);
    t = 0 inside the interval: not this route. Li2 at 1, -1, 1/2, 0 is written out (Euler, Landen)."""
    from fractions import Fraction
    from .calculus import _linear
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    if prob.params or isinf(a) or isinf(b):
        return None
    c, u, v = Fraction(1), None, None
    for t in (f.args if f.kind == "mul" else (f,)):
        r = ratvalue(t)
        if r is not None:
            c *= r
        elif t.kind == "call" and t.name == "log" and u is None:
            u = t.args[0]
        elif v is None and (t == x or t.kind == "pow" and ratvalue(t.args[1]) == -1):
            v = x if t == x else t.args[0]
        else:
            return None
    if u is None or v is None:
        return None
    lu, lv = _linear(u, x), _linear(v, x)
    if lu is None or lv is None:
        return None
    try:
        B, A, D, C = (Fraction(ratvalue(e)) for e in (lu[0], lu[1], lv[0], lv[1]))
    except TypeError:
        return None
    ra, rb = ratvalue(a), ratvalue(b)
    if ra is None or rb is None or not ra < rb or D == 0 or B == 0 or A * D == B * C:
        return None
    K = (A * D - B * C) / D
    ua, ub = A + B * ra, A + B * rb
    ta, tb = C + D * ra, C + D * rb
    if K <= 0 or ua < 0 or ub < 0 or (ua == 0 and ub == 0) or ta * tb < 0:
        return None
    if (ta == 0 or tb == 0) and K != 1:
        return None                                  # log K log|t| diverges at t = 0

    log = api.log

    def li2(z):
        z = Fraction(z)
        table = {Fraction(0): number(0), Fraction(1): pi ** 2 / 6, Fraction(-1): -pi ** 2 / 12,
                 Fraction(1, 2): pi ** 2 / 12 - log(number(2)) ** 2 / 2}
        return table[z] if z in table else api.polyLog(2, _q(z))

    val = li2(1 - ua / K) - li2(1 - ub / K)
    if K != 1:
        val = val + log(_q(K)) * (log(_q(abs(tb))) - log(_q(abs(ta))))
    else:                                            # the antiderivative -Li2(1 - (A + B x)) / D proved exactly
        from .integrate_fast import exact_check
        F = -api.polyLog(2, 1 - u) * _q(c / D)
        if exact_check(F, f, x):
            prob.preverified = True
            prob.trust = "exact (antiderivative checked in Q(x)[log, Li2])"
    return simp(val * _q(c / D))


def _binomial_route(prob):
    """W9-3: k x^m / (c + d x^n) over (0, oo) (and over the real line for even n) by Euler's integral
        int_0^oo x^m / (x^n + C) dx = C^((m + 1)/n - 1) pi / (n sin((m + 1) pi / n)),  C > 0, 0 <= m <= n - 2
    (G&R 3.241.2): the form Mathematica prints, pi / (8 sin(pi / 8)) for 1 / (x^8 + 1), without residue sums."""
    from fractions import Fraction
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    if prob.params or not (isinf(b) and str(b) == "oo") or not (a == 0 or (isinf(a) and str(a) == "-oo")):
        return None
    k, m, den = Fraction(1), 0, None
    for t in (f.args if f.kind == "mul" else (f,)):
        r = ratvalue(t)
        if r is not None:
            k *= r
        elif t == x:
            m += 1
        elif t.kind == "pow" and t.args[0] == x and ratvalue(t.args[1]) is not None and ratvalue(t.args[1]) > 0 \
                and ratvalue(t.args[1]).denominator == 1:
            m += int(ratvalue(t.args[1]))
        elif t.kind == "pow" and ratvalue(t.args[1]) == -1 and den is None:
            den = t.args[0]
        else:
            return None
    if den is None:
        return None
    cs = pcoeffs(den, x)
    if not cs or set(cs) - {0, max(cs)} or 0 not in cs:
        return None
    n = max(cs)
    c0, cn = ratvalue(cs[0]), ratvalue(cs[n])
    if c0 is None or cn is None or n < 2 or not 0 <= m <= n - 2:
        return None
    C, k = Fraction(c0) / Fraction(cn), k / Fraction(cn)
    if C <= 0:
        return None
    if isinf(a):                                 # the real line: n even (no real pole), odd m integrates to 0
        if n % 2:
            return None
        if m % 2:
            return number(0)
        k = 2 * k
    e = Fraction(m + 1, n) - 1
    val = _q(k) * _q(C) ** _q(e) * pi / (n * api.sin(_q(Fraction(m + 1, n)) * pi))
    return val


def _q(c):
    from fractions import Fraction
    c = Fraction(c)
    return number(c.numerator) if c.denominator == 1 else api.rational(c.numerator, c.denominator)


_ERRORS = (WolfSymbError, NotApplicable, ValueError, ZeroDivisionError, ArithmeticError, TypeError,
           KeyError, IndexError, RecursionError, NotImplementedError)


def realform(value, sample, params):
    """sqrt(P) with P < 0 at the sample written I sqrt(-P) (P depending on the parameters; the sign of P is
    taken to be that of the sample on the region), then simplified."""
    def fn(n):
        q = ratvalue(n.args[1]) if n.kind == "pow" else None
        if q is not None and q.denominator == 2 and (free_symbols(n.args[0]) & params):
            try:
                v = numval(n.args[0], sample)
            except Exception:  # noqa: BLE001
                return n
            if abs(v.imag) < 1e-14 and v.real < 0:
                return (I * sqrt(expand(-n.args[0]))) ** q.numerator
        return n
    new = rewrite(value, fn)
    return simp(new) if new != value else value


def _try(prob, routes, defer=False):
    f, x, a, b = prob.f, prob.x, prob.a, prob.b
    for name, route in routes:
        prob.conditions, prob.pv, prob.method = [], None, name
        prob.trust = "verified (numerical check)"
        prob.preverified = False
        try:
            value = route(prob)
        except NotApplicable as ex:
            if str(ex):
                prob.refusals.append((ex.specificity, name, str(ex)))
            value = None
        except _ERRORS:
            value = None
        if value is None:
            continue
        try:
            value = simp(value)
            if prob.params:
                value = realform(value, prob.sample, prob.params)
        except _ERRORS:
            pass
        if not prob.preverified and not verify(value, f, x, a, b, prob.sample, prob.pv):
            continue
        if calls(value, ("mpl",)) and not prob.params:
            value = _present(prob, value)
        if defer and calls(value, ("mpl",)):
            # unreduced G(...; 1) constants: the antiderivative route may give a more familiar form
            return ("deferred", value, (prob.method, prob.trust, list(prob.conditions), prob.pv))
        return _finish(prob, value)
    return None


def _integrate(f, x, a, b, assume):
    try:
        prob = Problem(f, x, a, b, assume)
    except WolfSymbError:
        return None
    early, late = _routes()
    r = _try(prob, early, defer=True)
    deferred = None
    if isinstance(r, tuple):
        deferred, r = r, None
    if r is not None:
        return r
    try:                                           # the antiderivative route (this hook is skipped inside)
        return prob.recurse(f, x, a, b, assume)
    except WolfSymbError as err:
        if deferred is not None:
            _, value, (prob.method, prob.trust, prob.conditions, prob.pv) = deferred
            return _finish(prob, value)
        r = _try(prob, late)
        if r is not None:
            return r
        if prob.params or len(_ACTIVE.get()) > 1:  # D5 only for top-level integrals without parameters
            raise _reason(prob, err)
        if (isinf(a) or isinf(b)) and _frequencies(f, x) and not _damped(f, x):
            raise _reason(prob, err)               # no certified value for undamped oscillatory tails
        if any(sp >= 3 or (sp >= 2 and ("pole" in why or "diverge" in why)) for sp, _, why in prob.refusals) \
                or "diverges" in str(err) or "pole" in str(err):
            raise _reason(prob, err)               # divergent (a pole inside the interval): nothing to identify
        r = _identified(prob)
        if r is None:
            raise _reason(prob, err)
        return r


def _reason(prob, err):
    """The error to report when every method failed: the most specific route refusal (a divergence proof, a
    failed condition) when there is one, else err; every refusal is in the error's data["refusals"]."""
    refusals = sorted(prob.refusals, key=lambda r: -r[0])
    data = dict(getattr(err, "data", None) or {})
    data["refusals"] = [{"method": m, "reason": why} for _, m, why in refusals]
    antider = str(err)
    specific = "diverges" in antider or "not elementary" in antider
    if refusals and refusals[0][0] >= 2 and not (specific and refusals[0][0] < 3):
        sp, m, why = refusals[0]
        new = UnsupportedDomainError(f"integrate: {why} ({m}); the antiderivative route: {antider}", data=data)
        return new
    try:
        err.data = data
    except Exception:  # noqa: BLE001
        pass
    return err


def _finish(prob, value):
    from .messages import message
    _LAST.clear()
    _LAST.update({"method": prob.method, "trust": prob.trust, "principal value": bool(prob.pv),
                  "conditions": list(prob.conditions)})
    if prob.pv:
        message("W_PRINCIPAL", f"integrate: the integral of {prob.f} diverges at the real poles "
                f"{[str(p) for p, _ in prob.pv]}; the result is its Cauchy principal value",
                principal_value=True)
    conds = []
    for c in prob.conditions:
        try:
            ct = api.truth(c, prob.sample)
        except Exception:  # noqa: BLE001
            ct = None
        if str(c) not in [str(q) for q in conds] and not (c.kind == "call" and c.name == "true"):
            conds.append(c)
    if conds and prob.assume is None:
        from .api import and_, function, piecewise
        lims = [(-api.symbol("oo") if str(v) == "-oo" else api.symbol("oo")) if isinf(v) else v
                for v in (prob.a, prob.b)]
        return piecewise([(value, and_(*conds))],
                         default=function("integral", 4)(prob.f, prob.x, *lims))
    return value


def _present(prob, value):
    """An exact value with unreduced G(...; 1) constants: a simpler form identified numerically (PSLQ at 50
    digits, agreement to 80 digits), with the exact form kept in the W_IDENTIFIED message; else the value."""
    cand = identifyConstant(value)
    if cand is None:
        return value
    from .messages import message
    checked = _ID_INFO.get("digits", 80)
    prob.trust = f"identified (numerical, checked to {checked} digits); exact form in the message data"
    message("W_IDENTIFIED", f"integrate: the exact value {value} (hyperlogarithms) equals {cand} numerically "
            f"(integer relation by PSLQ, checked to {checked} digits); the simpler form is not proved",
            trust="identified (numerical)", exact=str(value), digits=checked)
    return cand


def identifyConstant(c, digits: int = 50, check_digits: int = 80):
    """A combination of the basis constants (see identifyIntegral) equal to the constant expression c to
    check_digits digits, or None (a numerical identification)."""
    from .relations import find_integer_relation
    try:
        v = evaluate(c, backend="arb", digits=check_digits + 20)
    except WolfSymbError:
        return None
    vc = complex(v)
    if abs(vc.imag) > 1e-40 * max(1.0, abs(vc)) or abs(vc) < 1e-40:
        return None
    val = api.parse(_decimal(v.real))
    _ID_INFO.clear()
    for basis in _bases():
        rel = find_integer_relation([val] + basis, digits=digits, max_coeff=10 ** 5, method="pslq")
        if rel.status != "candidate" or rel.coefficients[0] == 0 or rel.check_digits < check_digits:
            continue
        a0 = rel.coefficients[0]
        _ID_INFO["digits"] = rel.check_digits
        return simp(sum((rational(-k, a0) * bb for k, bb in zip(rel.coefficients[1:], basis) if k), number(0)))
    hit = _identify_cyclotomic(c, vc)           # level-3/4/6 constants: graded bases, certified to 160 digits
    if hit is not None:
        _ID_INFO["digits"] = hit[1]
        return hit[0]
    return None


def _identified(prob):
    """D5: numerical identification of a parameter-free integral (None when nothing is found)."""
    try:
        r = identifyIntegral(prob.f, prob.x, prob.a, prob.b)
    except _ERRORS:
        r = None
    if r is None:
        return None
    from .messages import message
    _LAST.clear()
    _LAST.update({"method": "identification (PSLQ)", "trust": "identified (numerical)",
                  "principal value": False, "conditions": []})
    message("W_IDENTIFIED", f"integrate: {r} was identified numerically (integer relation at 50 digits, "
            "re-checked to 80 digits); it is not proved", trust="identified (numerical)")
    return r


# ---------------------------------------------------------------------------------------------- D5


def _bases():
    from .api import EulerGamma, gamma, log, zeta
    L2, G = log(2), catalan()
    s2, s3 = sqrt(2), sqrt(3)
    one = number(1)
    return [
        [one, pi, pi ** 2, pi ** 3, pi ** 4],
        [one, pi, pi ** 2, L2, pi * L2, L2 ** 2, zeta(3)],
        [one, pi, G, pi * L2, L2, pi ** 2, zeta(3)],
        [one, pi ** 2, pi * L2, pi ** 2 * L2, L2 ** 3, zeta(3), pi * G],
        [one, s2, s3, pi, pi * s2, pi * s3, log(1 + s2), log(3), pi * log(1 + s2)],
        [one, EulerGamma, pi, L2, log(pi), EulerGamma ** 2, pi ** 2],
        [one, gamma(rational(1, 4)) ** 2 / sqrt(pi), pi ** rational(3, 2) / gamma(rational(1, 4)) ** 2, pi],
        [one, pi ** 4, pi ** 2 * L2 ** 2, L2 ** 4, zeta(3) * L2, pi ** 2 * zeta(3), zeta(5)],
    ]


def identifyIntegral(f, x, a, b, digits: int = 50, check_digits: int = 80):
    """A closed form for the numerical integral of a parameter-free f: an integer relation (PSLQ) over a
    basis of constants (pi, log 2, zeta(3), Catalan's G, sqrt 2, sqrt 3, EulerGamma, Gamma(1/4), ...) found at
    `digits` digits and returned only when it agrees with the integral to `check_digits` digits; None
    otherwise. The result is a numerical identification, not a proof."""
    from .integration import integrate_numeric
    from .relations import find_integer_relation
    work = check_digits + 20                       # the relation search re-checks at digits + 30
    try:
        v = integrate_numeric(f, x, a, b, work)
        vc = complex(v)
        if abs(vc.imag) > 1e-30 * max(1.0, abs(vc)) or v.radius > 10.0 ** (-check_digits - 5):
            return None
        val = api.parse(_decimal(v.real))
    except WolfSymbError:
        hp = _hp_integral(f, x, a, b, work)          # endpoint singularities Arb's integrator does not converge on
        if hp is None:
            return None
        import mpmath as mp
        vc = complex(hp)
        val = api.parse(_decimal(mp.nstr(hp, work, strip_zeros=False)))
    if abs(vc) < 1e-40:
        return None
    for basis in _bases():
        rel = find_integer_relation([val] + basis, digits=digits, max_coeff=10 ** 5, method="pslq")
        if rel.status != "candidate" or rel.coefficients[0] == 0 or rel.check_digits < check_digits:
            continue
        a0 = rel.coefficients[0]
        cand = sum((rational(-c, a0) * bb for c, bb in zip(rel.coefficients[1:], basis) if c), number(0))
        cand = simp(cand)
        try:
            got = evaluate(cand - val, backend="arb", digits=check_digits + 10)
        except WolfSymbError:
            continue
        if abs(complex(got)) < 10.0 ** (-check_digits) * max(1.0, abs(vc)):
            return cand
    return None


def _hp_integral(f, x, a, b, dps: int):
    """A real mpmath value of the integral to about dps digits (tanh-sinh, which converges at logarithmic endpoint
    singularities), checked against a second run at a higher precision; None when they disagree."""
    import mpmath as mp
    try:
        vals = []
        for d in (dps, dps + 15):
            with mp.workdps(d + 10):
                fn = mpcallable(evaluable(f), x)
                lo, hi = (mp.mpmathify(numval(v, None, d + 10).real) for v in (a, b))
                vals.append(mp.quad(fn, [lo, hi]))
        with mp.workdps(dps):
            if abs(vals[0] - vals[1]) > mp.mpf(10) ** (-(dps - 10)) * max(1, abs(vals[1])):
                return None
            if isinstance(vals[1], mp.mpc) and abs(vals[1].imag) > mp.mpf(10) ** (-(dps - 10)):
                return None
            return mp.mpf(vals[1].real if isinstance(vals[1], mp.mpc) else vals[1])
    except Exception:  # noqa: BLE001
        return None


def _decimal(s) -> str:
    """A decimal string as an exact rational expression text."""
    s = str(s).strip()
    if "e" in s or "E" in s:
        m, e = s.lower().split("e")
        q = Fraction(m) * Fraction(10) ** int(e)
    else:
        q = Fraction(s)
    return f"({q.numerator})/({q.denominator})"


# ---------------------------------------------------------------------------------------------- cyclotomic constants
#
# Constants of hyperlogarithms with letters that are roots of unity of order 4 (I) or 3, 6 (sqrt(3) I): what the
# exact reductions of wolfsymb.hyperint leave (depth >= 2, weight >= 3) is identified over the products of
# primitive real constants of the level, graded by weight (level 4: pi, log 2 | Catalan | zeta(3),
# Im Li3((1 + I)/2) | Li4(1/2), beta(4), Re and Im Li4((1 + I)/2); levels 3 and 6: pi, log 2, log 3 |
# polygamma(1, 1/3) (Clausen) | zeta(3), Li3(1/3) | ..., each also times sqrt(3)). A relation is searched by PSLQ
# and kept only when the candidate agrees with the exact form to _CERTIFY_DIGITS digits (Arb).

_CERTIFY_DIGITS = 160
_CYCLOTOMIC_MAX_BASIS = 24      # PSLQ size limit (seconds grow like the cube of it)
_CYCLOTOMIC_SECONDS = 2.5      # no new search after this long
_ID_INFO: dict = {}


def _weight_of(c) -> int:
    """The largest weight of the polylogarithmic constants in c (mpl and hpl words, polyLog, zeta, polygamma)."""
    w = 1
    for n in calls(c):
        if n.name in ("mpl", "hpl"):
            w = max(w, len(n.args) - 1)
        elif n.name in ("polyLog", "PolyLog", "zeta") and intvalue(n.args[0]) is not None:
            w = max(w, intvalue(n.args[0]))
        elif n.name == "polygamma" and intvalue(n.args[0]) is not None:
            w = max(w, intvalue(n.args[0]) + 1)
        elif n.name == "mzv":
            w = max(w, sum(abs(intvalue(a) or 0) for a in n.args))
    return w


def _level_of(c):
    """3 (letters in Q(sqrt(3), I): levels 3 and 6), 4 (letters in Q(I)), else None."""
    words = calls(c, ("mpl",))
    if not words:
        return None
    s3 = False
    for n in words:
        for a in n.args[1:]:
            if any(m.kind == "pow" and m.args[0] == 3 for m in nodes(a)):
                s3 = True
    if s3:
        return 3
    return 4 if any(api._core.has_imaginary(a) for n in words for a in n.args[1:]) else None


def _primitives(level: int):
    """{weight: [real constants]} of the level (see above)."""
    from .api import log, polyLog, zeta
    if level == 4:
        h = (1 + I) / 2
        return {1: [pi, log(2)], 2: [catalan()], 3: [zeta(3), api.im(polyLog(3, h))],
                4: [polyLog(4, rational(1, 2)), dirichletBeta(4), api.re(polyLog(4, h)), api.im(polyLog(4, h))]}
    return {1: [pi, log(2), log(3)], 2: [api.polygamma(1, rational(1, 3))],
            3: [zeta(3), polyLog(3, rational(1, 3))], 4: [polyLog(4, rational(1, 3)), api.polygamma(3, rational(1, 3)),
                                                         polyLog(4, rational(1, 2))]}


def _monomials(prims, w: int):
    """The products of primitives of total weight exactly w (each product once)."""
    items = [(k, p) for k in sorted(prims) for p in prims[k]]
    out = []

    def go(i, rest, acc):
        if rest == 0:
            out.append(acc)
            return
        for j in range(i, len(items)):
            k, p = items[j]
            if k <= rest:
                go(j, rest - k, acc * p)
    go(0, w, number(1))
    return out


def _identify_cyclotomic(c, vc):
    """(candidate, certified digits) for a real constant c with level-3/4/6 hyperlogarithm constants, or None."""
    from .relations import find_integer_relation
    level = _level_of(c)
    if level is None:
        return None
    w = _weight_of(c)
    if w > 4:
        return None
    prims = _primitives(level)
    import time as _time
    t_start = _time.perf_counter()
    tries = [_monomials(prims, w)]
    tries.append([m for k in range(0, w + 1) for m in _monomials(prims, k)])
    for basis in tries:
        if level == 3:
            basis = basis + [sqrt(3) * m for m in basis]
        if len(basis) > _CYCLOTOMIC_MAX_BASIS or _time.perf_counter() - t_start > _CYCLOTOMIC_SECONDS:
            continue                    # PSLQ cost grows steeply with the basis: give up, the exact form stays
        digits = max(60, 5 * len(basis) + 30)
        try:
            v = evaluate(c, backend="arb", digits=digits + max(30, digits // 2) + 20)   # the relation is re-checked there
            val = api.parse(_decimal(v.real))
            rel = find_integer_relation([val] + basis, digits=digits, max_coeff=10 ** 6, method="pslq")
        except (WolfSymbError, ValueError, ZeroDivisionError):
            continue
        if rel.status != "candidate" or rel.coefficients[0] == 0:
            continue
        a0 = rel.coefficients[0]
        cand = simp(sum((rational(-k, a0) * bb for k, bb in zip(rel.coefficients[1:], basis) if k), number(0)))
        try:
            d = evaluate(cand - c, backend="arb", digits=_CERTIFY_DIGITS + 20)
        except WolfSymbError:
            continue
        if abs(complex(d)) < 10.0 ** (-_CERTIFY_DIGITS) * max(1.0, abs(vc)):
            return cand, _CERTIFY_DIGITS
    return None
