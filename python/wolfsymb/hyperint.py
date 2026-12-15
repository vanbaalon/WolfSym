"""Hyperlogarithm integration (integration plan D2, after Brown's algorithm and Panzer's HyperInt).

An integrand over [0, 1] is written as a sum of rational functions of x times hyperlogarithms
G(a1, ..., an; x) = int_0^x dt/(t - a1) G(a2, ..., an; t) with constant letters (logarithms of rational
functions are factored over Q(i) and radicals; polylogarithms, hpl, mpl, atan, asin, ... are converted
through their derivatives; products are shuffled). The primitive is again of that form: partial fractions
in x, c/(x - s) G(w) -> c G(s, w), other terms by parts. The value is the regularised limit at x = 1 minus
the one at x = 0 (expansions in x and log x with trailing zeros shuffled out at 0, and the path
composition G(w; x) = sum G(1 - w[:k]; 1 - x) G(w[k:]; 1) at 1); divergent terms must cancel.
Constants G(w; 1) are shuffle-regularised; with letters 0, 1, -1 they are multiple zeta values and
alternating sums (then reduced by zeta_reduce), with letters 0, +-I in depth one Dirichlet beta values,
otherwise mpl(1, w) (exact and numerically evaluable). Words whose letters are multiples of one parameter
are rescaled: G(0, 1/x; 1) = G(0, 1; x).

Intervals [a, b], [a, oo) and (-oo, oo) are mapped to [0, 1]; square roots of perfect squares are removed
(the sign at sample points), and sqrt(1 - t^2), sqrt(t), sqrt(1 - t), sqrt(t (1 - t)) by a rational
substitution. An integrand that needs a letter which is not a radical over Q(i)(parameters) is not linearly
reducible here (NotReducible).

>>> from wolfsymb import symbols, log, integrate
>>> x, y = symbols("x y")
>>> integrate(log(x) * log(1 - x) / x, x, 0, 1)            # zeta(3)
>>> iteratedIntegral(-log(x*y)/(1 - x*y), [(y, 0, 1), (x, 0, 1)])   # 2 zeta(3)
"""

from __future__ import annotations

import cmath
import math
from fractions import Fraction
from functools import lru_cache

from . import api
from ._core import Expr
from .api import I, diff, factor, fraction, log, number, pi, rational, substitute, together
from .definite import (NotApplicable, apartfull, calls, catalan, csqrt, depends, dirichletBeta, factors, intvalue,
                       isinf, isrational, iszero, laurent, nodes, numval, pcoeffs, ratvalue, rewrite, roots)

__all__ = ["hyperlogIntegrate", "iteratedIntegral", "toHyperlogs", "hyperlogValue", "NotReducible"]


class NotReducible(NotApplicable):
    """The integrand is not linearly reducible by this implementation."""


_TRANSCENDENTAL = {"log", "hpl", "mpl", "PolyLog", "polyLog", "polylog", "Li2", "Li3", "atan", "asin", "acos",
                   "atanh", "asinh", "acot"}
_FORBIDDEN = {"exp", "sin", "cos", "tan", "sinh", "cosh", "tanh", "ellipticK", "ellipticE", "besselJ", "erf"}
_ZERO = number(0)


def _add(d, w, c):
    d[w] = d.get(w, _ZERO) + c


def _clean(d):
    out = {}
    for w, c in d.items():
        c = together(c)
        if c != 0:
            out[w] = c
    return out


def _shuffle(a, b) -> dict:
    from .polylog import shuffle
    return shuffle(a, b)


def _product(d1, d2):
    out = {}
    for w1, c1 in d1.items():
        for w2, c2 in d2.items():
            if not w1:
                _add(out, w2, c1 * c2)
            elif not w2:
                _add(out, w1, c1 * c2)
            else:
                for w, n in _shuffle(w1, w2).items():
                    _add(out, w, c1 * c2 * n)
    return _clean(out)


def _scale(d, c):
    return {w: v * c for w, v in d.items()}


# ---------------------------------------------------------------------------------------------- words


@lru_cache(maxsize=None)
def _trailing(w):
    """G(w; s) = sum c log(s)^k G(u; s) with u not ending in 0: {(k, u): c}."""
    if not w or w[-1] != 0:
        return {(0, w): Fraction(1)}
    m = 0
    while m < len(w) and w[len(w) - 1 - m] == 0:
        m += 1
    if m == len(w):
        return {(m, ()): Fraction(1, math.factorial(m))}
    u = w[:len(w) - m]
    out: dict = {}
    for (k, v), c in _trailing(u + (_ZERO,) * (m - 1)).items():   # G(0) G(u 0^(m-1))
        out[(k + 1, v)] = out.get((k + 1, v), 0) + c
    for p in range(len(u)):
        ww = u[:p] + (_ZERO,) + u[p:] + (_ZERO,) * (m - 1)
        for key, c in _trailing(ww).items():
            out[key] = out.get(key, 0) - c
    return {key: c / m for key, c in out.items() if c != 0}


@lru_cache(maxsize=None)
def _leading(u):
    """Shuffle regularisation of leading letters 1 at argument 1 (G(1; 1) = 0): {convergent u': c}."""
    if not u or u[0] != 1:
        return {u: Fraction(1)}
    m = 0
    while m < len(u) and u[m] == 1:
        m += 1
    v = u[m:]
    if not v:
        return {}
    out: dict = {}
    for i in range(1, len(v) + 1):
        ww = (number(1),) * (m - 1) + v[:i] + (number(1),) + v[i:]
        for key, c in _leading(ww).items():
            out[key] = out.get(key, 0) - c
    return {key: c / m for key, c in out.items() if c != 0}


def _regwords(w):
    """The shuffle-regularised G(w; 1) as {convergent word: rational}."""
    out: dict = {}
    for (k, u), c in _trailing(w).items():
        if k:
            continue                     # G(0; 1) = log 1 = 0
        for v, c2 in _leading(u).items():
            out[v] = out.get(v, 0) + c * c2
    return {v: c for v, c in out.items() if c != 0}


@lru_cache(maxsize=None)
def _gseries(u, N):
    """Taylor coefficients [c_0, ..., c_N] of G(u; s) at s = 0 (u nonempty, last letter nonzero)."""
    if not u:
        return tuple([number(1)] + [_ZERO] * N)
    a = u[-1]
    S = [_ZERO] + [together(-1 / (j * a ** j)) for j in range(1, N + 1)]
    for a in reversed(u[:-1]):
        if a == 0:
            S = [_ZERO] + [together(S[j] / j) for j in range(1, N + 1)]
        else:
            P = [together(-sum((S[j] / a ** (m - j + 1) for j in range(0, m + 1)), _ZERO)) for m in range(N + 1)]
            S = [_ZERO] + [together(P[m - 1] / m) for m in range(1, N + 1)]
    return tuple(S)


def _gexpand(w, N):
    """G(w; s) near s = 0 as {k: [c_0..c_N]}: sum_k log(s)^k sum_j c_j s^j."""
    out: dict = {}
    for (k, u), c in _trailing(w).items():
        S = _gseries(u, N)
        cur = out.setdefault(k, [_ZERO] * (N + 1))
        for j in range(N + 1):
            if S[j] != 0:
                cur[j] = cur[j] + S[j] * rational(c.numerator, c.denominator)
    return out


# ---------------------------------------------------------------------------------------------- constants


def _gauss(c):
    """(p, q) Fractions of a Gaussian rational c = p + q I, else None."""
    if not isinstance(c, Expr) or not c.is_number():
        return None
    v = ratvalue(c)
    if v is not None:
        return v, Fraction(0)
    re_, im_ = ratvalue(together(api.re(c))), ratvalue(together(api.im(c)))
    if re_ is None or im_ is None:
        return None
    return re_, im_


def _q(v: Fraction):
    return rational(v.numerator, v.denominator)


def _logc(c):
    """log of a constant, with the sign or argument of Gaussian rationals taken out (multiples of pi/4)."""
    g = _gauss(c)
    if g is None:
        return _logalg(c)
    p_, q_ = g
    if q_ == 0:
        if p_ > 0:
            return log(c)
        if p_ < 0:
            return log(_q(-p_)) + I * pi
        raise ZeroDivisionError("log(0)")
    if p_ == 0:
        return log(_q(abs(q_))) + (I * pi / 2 if q_ > 0 else -I * pi / 2)
    th = math.atan2(float(q_), float(p_)) / (math.pi / 4)
    k = round(th)
    if abs(th - k) < 1e-12:
        r2 = p_ * p_ + q_ * q_
        return log(_q(r2)) / 2 + I * pi * rational(k, 4)
    return log(c)


def _logalg(c):
    """log of an algebraic constant whose argument is a rational multiple of pi (denominator <= 24) and
    whose squared modulus is rational (both identified at 40 digits): log|c| + I arg c; else log(c)."""
    if not isinstance(c, Expr) or api.free_symbols(c):
        return log(c)
    try:
        v = api.evaluate(c, backend="arb", digits=45)
        import mpmath as mp
        with mp.workdps(45):
            z = mp.mpc(v.real, v.imag)
            th = mp.arg(z) / mp.pi
            m2 = abs(z) ** 2
            for q in range(1, 25):
                p_ = mp.nint(th * q)
                if abs(th * q - p_) < mp.mpf(10) ** -35:
                    break
            else:
                return log(c)
            fm = Fraction(str(mp.nstr(m2, 40))).limit_denominator(10 ** 6)
            if abs(m2 - mp.mpf(fm.numerator) / fm.denominator) > mp.mpf(10) ** -35:
                return log(c)
        lm = log(_q(fm)) / 2 if fm != 1 else _ZERO
        return lm + I * pi * rational(int(p_), q)
    except Exception:  # noqa: BLE001
        return log(c)


# Li2 at points of Q(i) reached from known values by reflection, inversion, Landen and duplication
_LI2_SEEDS = None


def _li2_seeds():
    global _LI2_SEEDS
    if _LI2_SEEDS is None:
        L2, G = log(2), catalan()
        _LI2_SEEDS = {(Fraction(0), Fraction(0)): _ZERO, (Fraction(1), Fraction(0)): pi ** 2 / 6,
                      (Fraction(-1), Fraction(0)): -pi ** 2 / 12,
                      (Fraction(1, 2), Fraction(0)): pi ** 2 / 12 - L2 ** 2 / 2,
                      (Fraction(0), Fraction(1)): -pi ** 2 / 48 + I * G,
                      (Fraction(0), Fraction(-1)): -pi ** 2 / 48 - I * G}
    return _LI2_SEEDS


def _cexpr(z):
    return _q(z[0]) + I * _q(z[1])


def _li2check(z, val) -> bool:
    import mpmath as mp
    with mp.workdps(40):
        zz = mp.mpc(mp.mpf(z[0].numerator) / z[0].denominator, mp.mpf(z[1].numerator) / z[1].denominator)
        ref = complex(mp.polylog(2, zz))
    try:
        got = numval(val, None, 30)
    except Exception:  # noqa: BLE001
        return False
    return abs(got - ref) < 1e-25 * max(1.0, abs(ref))


@lru_cache(maxsize=None)
def _li2key(z, depth):
    seeds = _li2_seeds()
    if z in seeds:
        return seeds[z]
    if depth == 0:
        return None
    one = (Fraction(1), Fraction(0))
    p_, q_ = z
    n2 = p_ * p_ + q_ * q_
    ze = _cexpr(z)
    cands = []
    # reflection Li2(z) = pi^2/6 - log(z) log(1 - z) - Li2(1 - z)
    w = (1 - p_, -q_)
    if n2 != 0 and w != (0, 0):
        cands.append((w, lambda L, w=w: pi ** 2 / 6 - _logc(ze) * _logc(_cexpr(w)) - L))
    # inversion Li2(z) = -pi^2/6 - log(-z)^2/2 - Li2(1/z)
    if n2 != 0:
        w = (p_ / n2, -q_ / n2)
        cands.append((w, lambda L: -pi ** 2 / 6 - _logc(-ze) ** 2 / 2 - L))
    # Landen Li2(z) = -log(1 - z)^2/2 - Li2(z/(z - 1))
    d = (p_ - 1) ** 2 + q_ * q_
    if d != 0:
        w = ((p_ * (p_ - 1) + q_ * q_) / d, (q_ * (p_ - 1) - p_ * q_) / d)
        cands.append((w, lambda L, d=d: -_logc(1 - ze) ** 2 / 2 - L))
    # duplication Li2(z) = Li2(z^2)/2 - Li2(-z)
    w2, wm = (p_ * p_ - q_ * q_, 2 * p_ * q_), (-p_, -q_)
    if wm in seeds or w2 in seeds:
        A = _li2key(w2, depth - 1)
        B = _li2key(wm, depth - 1)
        if A is not None and B is not None:
            val = A / 2 - B
            if _li2check(z, val):
                return val
    for w, fn in cands:
        if max(abs(w[0].numerator), abs(w[0].denominator), abs(w[1].numerator), abs(w[1].denominator)) > 64:
            continue
        L = _li2key(w, depth - 1)
        if L is None:
            continue
        val = fn(L)
        if _li2check(z, val):
            return val
    return None


def li2exact(c):
    """Li2(c) in closed form for a Gaussian rational c on the orbit of 0, +-1, 1/2, +-I under the dilogarithm
    identities (2, 1 +- I, (1 +- I)/2, ...), else None."""
    g = _gauss(c)
    if g is None:
        return None
    return _li2key(g, 4)


# ---------------------------------------------------------------------------------------------- roots of unity
#
# Letters that are roots of unity of order N = 3, 4, 6 (denominators x^2 + x + 1, x^2 - x + 1, x^2 + 1, x^3 + 1, ...)
# give polylogarithms at roots of unity. Li_n(exp(2 pi I k/N)) = N^-n sum_j exp(2 pi I j k/N) zeta(n, j/N) with the
# Hurwitz values reduced to zeta(n) and one constant per level, zeta(n, 1/3) (N = 3, 6) or zeta(n, 1/4) (N = 4):
# for odd n those reduce too (the reflection formula), for even n they are polygamma(n - 1, 1/3) or
# polygamma(n - 1, 1/4) (Clausen values: Cl2(2 pi/3) = sqrt(3) (polygamma(1, 1/3) - 2 pi^2/3)/9; polygamma(1, 1/4) =
# pi^2 + 8 Catalan). Dilogarithms at points whose orbit under z -> 1 - z, 1/z, z/(z - 1) meets a root of unity
# (omega/(omega - 1), 1 - omega, ...) follow from the functional equations.

_UNITY_LEVELS = (1, 2, 3, 4, 6)


def _root_of_unity(z):
    """(k, N) with z = exp(2 pi I k/N) exactly (N in 1, 2, 3, 4, 6; 0 <= k < N), else None."""
    if not isinstance(z, Expr) or api.free_symbols(z):
        return None
    try:
        v = complex(api.evaluate(z, backend="arb", digits=30))
    except Exception:  # noqa: BLE001
        return None
    if abs(abs(v) - 1) > 1e-12:
        return None
    th = cmath.phase(v) / (2 * math.pi)
    for N in _UNITY_LEVELS:
        k = round(th * N)
        if abs(th * N - k) < 1e-12:
            try:
                zz = api.expand(_cnorm(z))
                ok = together(api.expand(zz ** N) - 1) == 0 or api.simplify(api.expand(zz ** N) - 1) == 0
            except Exception:  # noqa: BLE001
                ok = False
            return (k % N, N) if ok else None
    return None


def _cs12(r: int):
    """(cos, sin) of 2 pi r/12, exactly."""
    s3 = api.sqrt(3)
    cos = [number(1), s3 / 2, rational(1, 2), _ZERO, rational(-1, 2), -s3 / 2, number(-1), -s3 / 2, rational(-1, 2),
           _ZERO, rational(1, 2), s3 / 2]
    return cos[r % 12], cos[(r - 3) % 12]


def _zeta_n(n: int):
    from .definite import _zeta_even
    return _zeta_even(n) if n % 2 == 0 else api.zeta(n)


def _cot_derivative(m: int, cval):
    """(d/dq)^m cot(pi q) at the point where cot(pi q) = cval."""
    c = api.symbol("hlogcot")
    P = c
    for _ in range(m):
        P = api.expand(-pi * (1 + c ** 2) * diff(P, c))
    return api.expand(substitute(P, {c: cval}))


@lru_cache(maxsize=None)
def _hurwitz_basic(n: int, b: int):
    """zeta(n, 1/b) for b = 3, 4: polygamma(n - 1, 1/b)/(n - 1)! for even n; for odd n reduced to zeta(n) and
    pi^n (zeta(n, 1/b) + zeta(n, 1 - 1/b) is a multiple of zeta(n); their difference follows from the reflection
    formula zeta(n, 1 - q) - zeta(n, q) = -pi (d/dq)^(n - 1) cot(pi q)/(n - 1)!)."""
    if n % 2 == 0:
        return api.polygamma(n - 1, rational(1, b)) * rational(1, math.factorial(n - 1))
    S = (3 ** n - 1) * _zeta_n(n) if b == 3 else (4 ** n - 2 ** n) * _zeta_n(n)
    cval = 1 / api.sqrt(3) if b == 3 else number(1)
    D = pi * _cot_derivative(n - 1, cval) * rational(1, math.factorial(n - 1))
    return api.expand((S + D) / 2)


def _hurwitz(n: int, q: Fraction):
    """zeta(n, q) for q in {1/6, 1/4, 1/3, 1/2, 2/3, 3/4, 5/6, 1} in the basis above."""
    Z = _zeta_n(n)
    if q == 1:
        return Z
    if q == Fraction(1, 2):
        return (2 ** n - 1) * Z
    if q.denominator == 4:
        h = _hurwitz_basic(n, 4)
        return h if q.numerator == 1 else (4 ** n - 2 ** n) * Z - h
    h13 = _hurwitz_basic(n, 3)
    h23 = (3 ** n - 1) * Z - h13
    if q == Fraction(1, 3):
        return h13
    if q == Fraction(2, 3):
        return h23
    if q == Fraction(1, 6):                          # duplication: zeta(n, 1/6) + zeta(n, 2/3) = 2^n zeta(n, 1/3)
        return 2 ** n * h13 - h23
    if q == Fraction(5, 6):
        return 2 ** n * h23 - h13
    raise ValueError(q)


@lru_cache(maxsize=None)
def _li_unity(n: int, k: int, N: int):
    """Li_n(exp(2 pi I k/N)) for n >= 2, N in 1, 2, 3, 4, 6, exactly."""
    total = _ZERO
    for j in range(1, N + 1):
        cs, sn = _cs12((12 // N) * j * k)
        total = total + (cs + I * sn) * _hurwitz(n, Fraction(j, N))
    return api.expand(total * rational(1, N ** n))


def _cnorm(e):
    """A complex algebraic constant with a real denominator (rationalised)."""
    from .definite import radsimp
    from .risch import _conj
    try:
        e = together(e)
        n_, d_ = fraction(e)
        if api._core.has_imaginary(d_):
            c = _conj(d_)
            n_, d_ = api.expand(n_ * c), api.expand(d_ * c)
        return radsimp(together(n_ / d_))
    except Exception:  # noqa: BLE001
        return e


def _li2_direct(z):
    """Li2(z) from the tables: Gaussian rationals on the known orbit, roots of unity; else None."""
    if z == 0:
        return _ZERO
    if _gauss(z) is not None:
        return li2exact(z)
    ru = _root_of_unity(z)
    if ru is not None:
        k, N = ru
        if N == 4:
            return _li_const(2, I if k == 1 else -I)
        return _li_unity(2, k, N)
    return None


def _li2_ref(z):
    import mpmath as mp
    try:
        v = complex(api.evaluate(z, backend="arb", digits=40))
    except Exception:  # noqa: BLE001
        return None
    with mp.workdps(40):
        return complex(mp.polylog(2, mp.mpc(v.real, v.imag)))


def li2alg(z, depth: int = 2):
    """Li2(z) for an algebraic constant z whose orbit under z -> 1 - z, 1/z, z/(z - 1) (depth <= 2) reaches a
    tabulated value (li2exact or a root of unity of order 3, 4, 6), checked numerically; else None."""
    z = _cnorm(z)
    val = _li2_direct(z)
    if val is not None or depth == 0:
        return val
    ref = _li2_ref(z)
    if ref is None:
        return None
    one = number(1)
    maps = []
    if z != 0 and z != 1:
        maps.append((one - z, lambda L: pi ** 2 / 6 - _logc(z) * _logc(_cnorm(one - z)) - L))
        maps.append((1 / z, lambda L: -pi ** 2 / 6 - _logc(_cnorm(-z)) ** 2 / 2 - L))
        maps.append((z / (z - 1), lambda L: -_logc(_cnorm(one - z)) ** 2 / 2 - L))
    for w, fn in maps:
        w = _cnorm(w)
        L = li2alg(w, depth - 1)
        if L is None:
            continue
        try:
            val = fn(L)
            got = numval(val, None, 30)
        except Exception:  # noqa: BLE001
            continue
        if abs(got - ref) < 1e-12 * max(1.0, abs(ref)):     # identities hold exactly; this picks the branch
            return val
    return None


def _clausen2(q: Fraction):
    """Cl2(2 pi q) = Im Li2(exp(2 pi I q)) for a rational q with denominator 1, 2, 3, 4 or 6 (Hurwitz values),
    else None."""
    q = q - math.floor(q)
    N = q.denominator
    if N not in _UNITY_LEVELS:
        return None
    k = q.numerator
    total = _ZERO
    for j in range(1, N + 1):
        _, sn = _cs12((12 // N) * j * k)
        if sn != 0:
            total = total + sn * _hurwitz(2, Fraction(j, N))
    return api.expand(total * rational(1, N ** 2))


def _rational_angle(v: float):
    """v/pi as a Fraction with denominator dividing 12, else None."""
    t = v / math.pi * 12
    k = round(t)
    return Fraction(k, 12) if abs(t - k) < 1e-12 else None


def _li2_kummer(z):
    """Li2(z) for z = r exp(I theta) with r^2 rational and theta, omega = arg(1/(1 - z)) rational multiples of pi
    (denominators dividing 12): Im Li2(z) = omega log r + (Cl2(2 theta) + Cl2(2 omega) - Cl2(2 theta + 2 omega))/2
    (Kummer, Lewin 5.2) exactly, Re Li2(z) kept as (Li2(z) + Li2(conj z))/2 (the same expression for z and conj z,
    so it cancels in real combinations); None when the angles are not of that kind."""
    from .risch import _conj
    try:
        v = complex(api.evaluate(z, backend="arb", digits=30))
        r2 = _cnorm(api.expand(z * _conj(z)))
    except Exception:  # noqa: BLE001
        return None
    if abs(v.imag) < 1e-14 or ratvalue(r2) is None:
        return None
    th = _rational_angle(cmath.phase(v))
    om = _rational_angle(cmath.phase(1 / (1 - v)))
    if th is None or om is None:
        return None
    parts = [_clausen2(th), _clausen2(om), _clausen2(th + om)]
    if any(p_ is None for p_ in parts):
        return None
    im_part = pi * _q(om) * log(r2) / 2 + (parts[0] + parts[1] - parts[2]) / 2
    zc = api.expand(_cnorm(_conj(z)))
    re_part = (api.polyLog(2, api.expand(z)) + api.polyLog(2, zc)) / 2
    return re_part + I * api.expand(im_part)


def _li2any(c):
    v = li2exact(c) if _gauss(c) is not None else None
    if v is None:
        v = li2alg(c)
    if v is None:
        v = _li2_kummer(_cnorm(c))
        if v is not None:
            ref = _li2_ref(c)
            try:
                if ref is None or abs(numval(v, None, 30) - ref) > 1e-12 * max(1.0, abs(ref)):
                    v = None
            except Exception:  # noqa: BLE001
                v = None
    return v


def _depth2(a, b):
    """G(a, b; 1) for nonzero constants a != b: Li2(a/(a - b)) - Li2((a - 1)/(a - b)) + log(1 - a/b) log(1 - 1/a),
    checked numerically; None when a dilogarithm is not known in closed form or the branches disagree."""
    A, B = _li2any(together(a / (a - b))), _li2any(together((a - 1) / (a - b)))
    if A is None or B is None:
        return None
    try:
        val = A - B + _logc(together(1 - a / b)) * _logc(together(1 - 1 / a))
    except ZeroDivisionError:
        return None
    try:
        ref = numval(api.mpl(1, a, b), None, 30)
        got = numval(val, None, 30)
    except Exception:  # noqa: BLE001
        return None
    return val if abs(got - ref) < 1e-20 * max(1.0, abs(ref)) else None


def _mzv_of_word(u):
    """G(u; 1) for a convergent word in the letters 0, 1, -1: (-1)^k mzv(signed indices)."""
    idx, zeros, prev = [], 0, 1
    for a in u:
        v = intvalue(a)
        if v == 0:
            zeros += 1
            continue
        idx.append((zeros + 1) * (v * prev))
        prev, zeros = v, 0
    k = len(idx)
    val = api.zeta(idx[0]) if (k == 1 and idx[0] > 0) else api.mzv(*idx)
    return val if k % 2 == 0 else -val


def _li_const(n, z):
    """Li_n(z) for a constant z where a closed form is known, else None."""
    if z == 1:
        return api.zeta(n) if n > 1 else None
    if z == -1:
        return -(1 - rational(1, 2 ** (n - 1))) * api.zeta(n) if n > 1 else -log(2)
    if z == I or z == -I:
        if n == 1:
            return -_logc(1 - z)
        re_ = -rational(1, 2 ** n) * (1 - rational(1, 2 ** (n - 1))) * api.zeta(n)
        b = dirichletBeta(n)
        return re_ + (I * b if z == I else -I * b)
    if z == rational(1, 2):
        L2 = log(2)
        if n == 1:
            return L2
        if n == 2:
            return pi ** 2 / 12 - L2 ** 2 / 2
        if n == 3:
            return rational(7, 8) * api.zeta(3) - pi ** 2 * L2 / 12 + L2 ** 3 / 6
    if n == 1:
        return -_logc(_cnorm(1 - z))
    ru = _root_of_unity(z)
    if ru is not None and ru[1] in (3, 6):
        return _li_unity(n, ru[0], ru[1])
    if n == 2:
        return _li2any(z)
    return None


def _hpl_or_mpl(arg, letters):
    """G(letters; arg) as hpl (letters 0, +-1) or mpl."""
    vals = [intvalue(a) for a in letters]
    if all(v in (0, 1, -1) for v in vals):
        if len(letters) == 1:
            return log(1 - arg / letters[0])
        sign = (-1) ** sum(1 for v in vals if v == 1)
        return sign * api.hpl(arg, *vals)
    return api.mpl(arg, *letters)


def _convergent_value(u):
    """G(u; 1) for a convergent word (not starting with 1, not ending with 0)."""
    if not u:
        return number(1)
    vals = [intvalue(a) for a in u]
    if all(v in (0, 1, -1) for v in vals):
        return _mzv_of_word(u)
    if all(v in (0, 1, 2) for v in vals):        # t -> 1 - t: letters 0, 1, 2 become 1, 0, -1
        return (-1) ** len(u) * _mzv_of_word(tuple(number(1 - v) for v in reversed(vals)))
    params = set().union(*[api.free_symbols(a) for a in u])
    nz = [a for a in u if a != 0]
    if all(a == 0 for a in u[:-1]):              # depth one: -Li_n(1/a)
        n, a = len(u), u[-1]
        li = _li_const(n, together(1 / a))
        if li is not None:
            return -li
    if len(u) == 2 and not params:
        d2 = _depth2(u[0], u[1]) if u[0] != u[1] else _logc(together(1 - 1 / u[0])) ** 2 / 2
        if d2 is not None:
            return d2
    if params:
        last = nz[-1]
        ratios = [together(a / last) for a in u]
        if not any(api.free_symbols(r) for r in ratios):
            return _hpl_or_mpl(together(1 / last), ratios)
    return api.mpl(1, *u)


def hyperlogValue(word) -> Expr:
    """The shuffle-regularised G(word; 1) (G(1; 1) = G(0; 1) = 0) as an exact expression."""
    w = tuple(api._as_expr(a) for a in word)
    total = _ZERO
    for u, c in _regwords(w).items():
        total = total + rational(c.numerator, c.denominator) * _convergent_value(u)
    return total


# ---------------------------------------------------------------------------------------------- primitive


def primitive(D, x):
    """An antiderivative of sum R(x) G(w; x): {w: R}."""
    work = _clean(D)
    out: dict = {}
    while work:
        w = max(work, key=len)
        R = together(work.pop(w))
        if R == 0:
            continue
        pf = apartfull(R, x)
        if pf is None:
            raise NotReducible(f"hyperlog: the denominator of {R} has no radical roots")
        poly, poles = pf
        P = _ZERO
        for s, ks in poles.items():
            for k, c in ks.items():
                if k == 1:
                    _add(out, (s,) + w, c)
                else:
                    P = P + c * (x - s) ** (1 - k) / (1 - k)
        for j, c in poly.items():
            P = P + c * x ** (j + 1) / (j + 1)
        P = together(P)
        if P != 0:
            _add(out, w, P)
            if w:
                _add(work, w[1:], -P / (x - w[0]))
    return _clean(out)


def _const_term(total, sample):
    """The constant of {(logpower, power): c} after checking that the divergent coefficients vanish."""
    for (k, q), c in total.items():
        if (k, q) != (0, 0) and not iszero(c, sample):
            raise NotReducible(f"hyperlog: a divergent term log^{k} * s^{q} does not cancel (the integral diverges?)")
    return total.get((0, 0), _ZERO)


def regvalue(F, x, point, sample=None):
    """The regularised limit of sum R(x) G(w; x) at x = 0 or x = 1."""
    total: dict = {}
    for w, R in F.items():
        L = laurent(R, x, point, 0)
        if not L:
            continue
        p = max(0, -min(L))
        if point == 0:
            E = _gexpand(w, p)
        else:
            E = {}
            for k in range(len(w) + 1):
                cst = hyperlogValue(w[k:])
                if cst == 0:
                    continue
                head = tuple(together(1 - a) for a in w[:k])
                for lp, cs in _gexpand(head, p).items():
                    cur = E.setdefault(lp, [_ZERO] * (p + 1))
                    for j in range(p + 1):
                        if cs[j] != 0:
                            cur[j] = cur[j] + cs[j] * cst
        for e, r in L.items():
            if point == 1 and e % 2:
                r = -r                               # (x - 1)^e = (-s)^e
            for lp, cs in E.items():
                for q in range(e, 1):
                    j = q - e
                    if j < len(cs) and cs[j] != 0:
                        total[(lp, q)] = total.get((lp, q), _ZERO) + r * cs[j]
    return _const_term(total, sample)


# ---------------------------------------------------------------------------------------------- conversion


class Converter:
    """Conversion of integrands on (0, 1) into {word: rational coefficient}."""

    def __init__(self, x, sample=None, points=None):
        self.x = x
        self.sample = dict(sample or {})
        self.points = points or [rational(1, 3), rational(1, 2), rational(4, 5)]
        self.depth = 0

    # -- square roots of perfect squares
    def ratsqrt(self, e):
        x = self.x

        def fn(n):
            if n.kind != "pow" or not depends(n.args[0], x):
                return n
            q = ratvalue(n.args[1])
            if q is None or q.denominator != 2 or not isrational(n.args[0], x):
                return n
            base = together(n.args[0])
            num, den = fraction(base)
            out = number(1)
            for part, sgn in ((num, 1), (den, -1)):
                f = factor(part)
                for fac in factors(f):
                    b, m = fac, 1
                    if fac.kind == "pow" and intvalue(fac.args[1]) is not None:
                        b, m = fac.args[0], intvalue(fac.args[1])
                    if depends(b, x):
                        if m % 2:
                            return n
                        out = out * b ** (sgn * (m // 2))
                    else:
                        out = out * (csqrt(fac) if sgn > 0 else 1 / csqrt(fac))
            sig = None
            for x0 in self.points:
                try:
                    r = numval(n.args[0] ** rational(1, 2) / out, {**self.sample, x: x0})
                except Exception:  # noqa: BLE001
                    return n
                s = 1 if abs(r - 1) < 1e-9 else (-1 if abs(r + 1) < 1e-9 else 0)
                if s == 0 or (sig is not None and s != sig):
                    return n
                sig = s
            return (sig * out) ** (2 * q)

        return rewrite(e, fn)

    # -- conversion
    def conv(self, e):
        x = self.x
        if not depends(e, x) or isrational(e, x):
            return {(): e}
        k = e.kind
        if k == "add":
            out: dict = {}
            for t in e.args:
                for w, c in self.conv(t).items():
                    _add(out, w, c)
            return _clean(out)
        if k == "mul":
            rat, rest = number(1), []
            for f in e.args:
                if isrational(f, x):
                    rat = rat * f
                else:
                    rest.append(f)
            d = {(): rat}
            for f in rest:
                d = _product(d, self.conv(f))
            return d
        if k == "pow":
            n = intvalue(e.args[1])
            if n is None or n < 1:
                raise NotReducible(f"hyperlog: cannot convert {e}")
            base = self.conv(e.args[0])
            d = {(): number(1)}
            for _ in range(n):
                d = _product(d, base)
            return d
        if k == "call":
            return self.call(e)
        raise NotReducible(f"hyperlog: cannot convert {e}")

    def call(self, e):
        x, name, args = self.x, e.name, e.args
        if name == "log" and isrational(args[0], x):
            return self.log(args[0])
        if name == "mpl" and args[0] == x and not any(depends(a, x) for a in args[1:]):
            return {tuple(args[1:]): number(1)}
        if name == "hpl" and args[0] == x:
            vals = [intvalue(a) for a in args[1:]]
            if all(v in (0, 1, -1) for v in vals):
                return {tuple(number(v) for v in vals): number((-1) ** sum(1 for v in vals if v == 1))}
        if name in ("PolyLog", "polyLog", "polylog") and intvalue(args[0]) and intvalue(args[0]) >= 1:
            n, g = intvalue(args[0]), args[1]
            c = together(g / x)
            if isrational(g, x) and not depends(c, x):
                return {(_ZERO,) * (n - 1) + (together(1 / c),): number(-1)}
        if name in ("Li2", "Li3"):
            return self.call(api.function("PolyLog", 2)(number(int(name[2])), args[0]))
        if name in _TRANSCENDENTAL or name in ("hpl", "mpl"):
            return self.byderivative(e)
        raise NotReducible(f"hyperlog: cannot convert {e}")

    def log(self, g):
        x = self.x
        num, den = fraction(together(g))
        out: dict = {}
        const = _ZERO
        lin = []                                     # (root, multiplicity with sign)
        for p, sgn in ((num, 1), (den, -1)):
            if not depends(p, x):
                const = const + sgn * _logc(p)
                continue
            rts = roots(p, x)
            if rts is None:
                raise NotReducible(f"hyperlog: log({g}) needs letters beyond radicals")
            pc = pcoeffs(p, x)
            const = const + sgn * _logc(pc[max(pc)])
            for s, m in rts:
                if s == 0:
                    _add(out, (_ZERO,), number(sgn * m))
                else:
                    const = const + sgn * m * _logc(together(-s))
                    _add(out, (s,), number(sgn * m))
                lin.append((s, sgn * m))
        # branch: the representation and log(g) may differ by 2 pi I k on (0, 1)
        ks = set()
        cv = numval(const, self.sample) if const != 0 else 0
        for x0 in self.points:
            try:
                lhs = numval(log(g), {**self.sample, x: x0})
            except Exception:  # noqa: BLE001
                raise NotReducible("hyperlog: log argument not evaluable")
            rhs = cv
            for s, m in lin:
                sv = numval(s, self.sample)
                xv = float(x0.to_python())
                rhs += m * (cmath.log(xv) if s == 0 else cmath.log(1 - xv / sv))
            kk = (lhs - rhs) / (2j * math.pi)
            if abs(kk.real - round(kk.real)) > 1e-8 or abs(kk.imag) > 1e-8:
                raise NotReducible("hyperlog: inconsistent logarithm branches")
            ks.add(int(round(kk.real)))
        if len(ks) != 1:
            raise NotReducible("hyperlog: log(g) jumps on the interval")
        const = const + 2 * pi * I * ks.pop()
        if const != 0:
            _add(out, (), const)
        return _clean(out)

    def derivative(self, phi):
        x = self.x
        name, args = phi.name, phi.args
        if name in ("PolyLog", "polyLog", "polylog"):
            n, g = intvalue(args[0]), args[1]
            if n == 1:
                return diff(g, x) / (1 - g)
            if n == 2:
                return -log(1 - g) * diff(g, x) / g
            return api.function(name, 2)(number(n - 1), g) * diff(g, x) / g
        return diff(phi, x)

    def at0(self, phi):
        """phi at x = 0 (exact), or None when it is singular there."""
        x = self.x
        if phi.name in ("PolyLog", "polyLog", "polylog"):
            n, g = intvalue(phi.args[0]), together(substitute(phi.args[1], {x: 0}))
            if g == 0:
                return _ZERO
            li = _li_const(n, g)
            return li if li is not None else api.hpl(g, *([0] * (n - 1) + [1]))
        try:
            v = substitute(phi, {x: _ZERO})
        except Exception:  # noqa: BLE001
            return None
        s = str(v)
        if "zoo" in s or "Indeterminate" in s or "oo" in s:
            return None
        try:
            numval(v, self.sample)
        except Exception:  # noqa: BLE001
            return None
        return v

    def byderivative(self, phi):
        if self.depth > 12:
            raise NotReducible("hyperlog: conversion too deep")
        x = self.x
        v0 = self.at0(phi)
        if v0 is None:
            raise NotReducible(f"hyperlog: {phi} is singular at the base point")
        d = self.ratsqrt(together(self.derivative(phi)))
        self.depth += 1
        try:
            D = self.conv(d)
        finally:
            self.depth -= 1
        P = primitive(D, x)
        c = v0 - regvalue(P, x, 0, self.sample)
        out = dict(P)
        _add(out, (), c)
        return _clean(out)


def toHyperlogs(f, x, sample=None) -> dict:
    """f on (0, 1) as {word: rational coefficient}: sum R(x) G(word; x)."""
    cv = Converter(x, sample)
    return cv.conv(cv.ratsqrt(api._as_expr(f)))


# ---------------------------------------------------------------------------------------------- intervals


def _rationalize(f, t, sample):
    """A rational substitution on (0, 1) removing sqrt(1 - t^2), sqrt(t), sqrt(1 - t), sqrt(t (1 - t)):
    (new integrand on (0, 1), True) or (f, False)."""
    rad = [n for n in nodes(f) if n.kind == "pow" and depends(n.args[0], t) and ratvalue(n.args[1]) is not None
           and ratvalue(n.args[1]).denominator == 2]
    bases = {together(n.args[0]) for n in rad}
    for c in calls(f, ("asin", "acos")):            # their derivatives contain sqrt(1 - g^2)
        if depends(c, t):
            bases.add(together(1 - c.args[0] ** 2))
    if not bases:
        return f, False
    u = t
    for kind, sub, jac, to_inf in (
            ("1-t^2", 2 * u / (1 + u ** 2), 2 * (1 - u ** 2) / (1 + u ** 2) ** 2, False),
            ("t", u ** 2, 2 * u, False),
            ("1-t", 1 - u ** 2, 2 * u, False),
            ("t(1-t)", u ** 2 / (1 + u ** 2), 2 * u / (1 + u ** 2) ** 2, True)):
        ref = {"1-t^2": 1 - t ** 2, "t": t, "1-t": 1 - t, "t(1-t)": t * (1 - t)}[kind]
        ok = all(not depends(together(b / ref), t) for b in bases)
        if not ok:
            continue
        g = together(substitute(f, {t: sub}) * jac) if not to_inf else substitute(f, {t: sub}) * jac
        if to_inf:                                   # u in (0, oo) -> u = v/(1 - v)
            g = substitute(g, {u: t / (1 - t)}) / (1 - t) ** 2
        cv = Converter(t, sample)
        g2 = cv.ratsqrt(g)
        if not any(n.kind == "pow" and depends(n.args[0], t) and ratvalue(n.args[1]) is not None
                   and ratvalue(n.args[1]).denominator == 2 for n in nodes(g2)):
            return g2, True
    return f, False


def _to_unit(f, x, a, b, t):
    """[(integrand in t on (0, 1))] for the interval (a, b)."""
    if isinf(a) and isinf(b):
        if str(a) == "-oo" and str(b) == "oo":
            return _to_unit(f, x, number(0), b, t) + _to_unit(substitute(f, {x: -x}), x, number(0), b, t)
        raise NotApplicable("empty interval")
    if isinf(b):
        if str(b) != "oo":
            raise NotApplicable("interval")
        if a == 0:                                   # (0, 1) and x = 1/t on (1, oo): letters s and 1/s
            return [substitute(f, {x: t}), substitute(f, {x: 1 / t}) / t ** 2]
        g = substitute(f, {x: a + t / (1 - t)}) / (1 - t) ** 2
        return [g]
    if isinf(a):
        if str(a) != "-oo":
            raise NotApplicable("interval")
        g = substitute(f, {x: b - t / (1 - t)}) / (1 - t) ** 2
        return [g]
    if a == 0 and b == 1:
        return [substitute(f, {x: t})]
    return [substitute(f, {x: a + (b - a) * t}) * (b - a)]


def hyperlogIntegrate(f, x, a=0, b=1, sample=None):
    """The integral of f over (a, b) by hyperlogarithms (exact, not simplified), or raises NotReducible."""
    from ._core import cite_use
    cite_use("Brown2009massless")
    cite_use("Panzer2015HyperInt")
    f = api._as_expr(f)
    a = a if isinf(a) else api._as_expr(a)
    b = b if isinf(b) else api._as_expr(b)
    t = api.symbol("hlogvar")
    total = _ZERO
    for g in _to_unit(f, x, a, b, t):
        g = Converter(t, sample).ratsqrt(g)
        g, _ = _rationalize(g, t, sample)
        D = toHyperlogs(g, t, sample)
        for w in D:
            for s in w:
                if s == 0 or s == 1:
                    continue
                v = numval(s, sample)
                if abs(v.imag) < 1e-14 and 0 < v.real < 1:
                    raise NotReducible(f"hyperlog: the letter {s} lies inside (0, 1): a singular integrand")
        P = primitive(D, t)
        total = total + regvalue(P, t, 1, sample) - regvalue(P, t, 0, sample)
    return total


def route(prob):
    """D2 route for wolfsymb.definite: integrands with logarithms or polylogarithms."""
    f, x = prob.f, prob.x
    cs = [c for c in calls(f) if depends(c, x)]
    if not any(c.name in _TRANSCENDENTAL for c in cs):
        return None
    if any(c.name not in _TRANSCENDENTAL for c in cs):
        return None
    return hyperlogIntegrate(f, x, prob.a, prob.b, prob.sample)


def iteratedIntegral(f, ranges, simplify_steps: bool = True):
    """int ... int f d(ranges[0]) ... d(ranges[-1]), one variable at a time (innermost first), each range
    (var, lo, hi) with lo, hi numbers or oo; inner integrals assume the outer variables inside their
    ranges. Uses wolfsymb.integrate (hyperlogarithms for the parametric steps)."""
    from .calculus import integrate
    from .definite import simp as _simp
    g = api._as_expr(f)
    for i, (v, lo, hi) in enumerate(ranges):
        outer = ranges[i + 1:]
        conds = []
        for (w, l2, h2) in outer:
            if isinf(l2) and isinf(h2):
                continue
            if isinf(l2):
                conds.append(f"{w} < {h2}")
            else:
                conds.append(f"{l2} < {w}" + ("" if isinf(h2) else f" < {h2}"))
        assume = " && ".join(conds) if conds else None
        g = integrate(g, v, lo, hi, assume=assume)
        if simplify_steps:
            g = _simp(g)
    return g
