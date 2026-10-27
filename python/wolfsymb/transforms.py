"""Integral transforms (core plan C7): Laplace, Fourier (Mathematica's ``FourierParameters``) and Mellin.

>>> t, s = symbols("t s")
>>> laplace_transform(t**2 * exp(-3*t), t, s)
2 / (s + 3)^3
>>> inverse_laplace_transform(1/(s**2 + 1), s, t)
sin(t)

**Distributions.** ``dirac_delta`` and ``heaviside_theta`` (script ``diracDelta``, ``heavisideTheta``) are
undefined heads here; ``unitStep`` is accepted as theta. The derivative of delta is ``diff(dirac_delta(t), t, n)``.
An undefined function stays as ``laplaceTransform(f(t), t, s)``, so ``laplace_transform(diff(f(t), t, 2), t, s)``
is ``s^2 laplaceTransform(f(t), t, s) - s f(0) - f'(0)`` with the initial values as symbols.

**Method (in this order).**

1. *Linearity and a table of base pairs* (powers with Gamma, sin, cos, sinh, cosh, Bessel J and I, erf, log;
   for Mellin exp, (1 + x)^-b, log(1 + x), sin, cos, arctan, erfc, Bessel J, theta; for Fourier Gaussians,
   exp(-a |x|), theta, sign, delta).
2. *Operational rules*: shift in t (theta) and in s (exponential factor), scaling, multiplication by t^n
   (derivatives in s), division by t (an integral of F over s), derivatives of f with initial values, delta and
   its derivatives, convolution, ``unitStep``/``heavisideTheta`` factors. Fourier: shift, modulation, x^n (derivatives in k).
3. *Rational functions* (inverse Laplace; Fourier of rational functions): the sum of residues of
   F(s) exp(s t) over the poles. Per irreducible factor q^k of the denominator over Q (``apart`` splits first) the
   residue at a root z of q is the coefficient of u^(k-1) in A(z+u) exp(u t) / Q(u)^k, with Q(u) = q(z+u)/u a
   polynomial in u and z; it is a rational function of z, summed over the roots of q: explicitly for degree
   <= 2 (real form through ``exp_to_trig``), as one ``rootSum`` for degree >= 3 (the style of ``linsys.py``).
   Factors exp(-a s) give heavisideTheta(t - a) times the shifted result. Fourier closes the contour in the
   half plane of the sign of the frequency, so the result is symmetric (``abs``) or a ``piecewise`` in the sign.
4. *Power-law kernels and the single-series Meijer-G class* (W7-3): t^g exp(-b/t) through K_nu, erfc(c/sqrt(t)),
   erfc(a sqrt(t) + k/(2 sqrt(t))), and kernels c t^g pFq(A; B; lam t^M) (Bessel J/I, trigonometric, erf of w t^m)
   transformed term by term (Adamchik-Marichev's G-function method restricted to one series, which is what these
   kernels need); inverses rational in sqrt(s + a) (partial fractions in sqrt(s + a), erf/erfc kernels),
   s^-rho pFq(A; B; lam/s^M) term by term, one shift of s, and for a sum without termwise inverses its expansion at
   s = oo with a fitted hypergeometric coefficient ratio (checked numerically against F). Fourier: the principal value
   of 1/x^n, and c exp(alpha k - beta |k|) in place of a piecewise pair.
5. *Fallback*: the definite-integration engine ``integrate(f, (t, 0, oo))`` (Mellin-Barnes / Meijer-G, hypergeometric
   and residue routes of ``definite.py``) with a convergence condition read from its ``piecewise`` result.

**Conditions.** ``conditions=True`` returns ``(value, condition)`` with the region of convergence
(``re(s) > sigma`` for Laplace, a strip for Mellin), as Mathematica's ``GenerateConditions -> True``.

**Convention (Mathematica).** ``fourier_transform(f, x, k, (a, b))`` = sqrt(|b|/(2 pi)^(1-a)) int f exp(i b k x) dx and
the inverse is sqrt(|b|/(2 pi)^(1+a)) int F exp(-i b k x) dk. Mellin: int x^(s-1) f dx.

**Algorithms and credit.** Laplace/Fourier/Mellin tables and operational calculus: Bateman Manuscript Project,
*Tables of Integral Transforms* I-II (Erdelyi et al., 1954); Oberhettinger, *Tables of Mellin Transforms* (1974).
Inversion of rational functions by the Heaviside expansion / residue theorem; the Mellin-Barnes route of the
fallback follows A. Adamchik and O. Marichev, "The algorithm for calculating integrals of hypergeometric type
functions and its realization in REDUCE system", ISSAC 1990, and K. Roach, "Meijer G function representations",
ISSAC 1997 (as in SymPy's ``meijerint`` and Mathematica's documented Laplace/Mellin methods; no code taken).
Cost: partial fractions O(M(n) log n) with FLINT, then k-th derivatives of a rational function of degree n per pole
of order k.
"""

from __future__ import annotations

import math
import re as _re
from functools import reduce

from . import _core, api
from ._core import Expr
from .errors import UnsupportedDomainError, UsageError

__all__ = ["laplace_transform", "inverse_laplace_transform", "fourier_transform", "inverse_fourier_transform",
           "mellin_transform", "inverse_mellin_transform", "dirac_delta", "heaviside_theta", "convolution"]

dirac_delta = api.function("diracDelta", 1)
heaviside_theta = api.function("heavisideTheta", 1)
convolution = api.function("convolution", 3)
_LAPLACE = api.function("laplaceTransform", 3)

_THETA = ("heavisideTheta", "unitStep")
_TRIG = ("sin", "cos")
_HYP = ("sinh", "cosh")


def _integrate(*args, **kw):
    from .calculus import integrate
    return integrate(*args, **kw)


class _NoRule(Exception):
    """Internal: no table or rule applies; the caller tries the next method."""


# ------------------------------------------------------------------------------------------------ helpers

def _e(x) -> Expr:
    return x if isinstance(x, Expr) else api._as_expr(x)


def _has(e: Expr, x: Expr) -> bool:
    return x in _core.free_symbols(e)


def _one() -> Expr:
    return api.number(1)


def _prod(items) -> Expr:
    return reduce(lambda a, b: a * b, items, _one())


def _terms(e: Expr, expand=True):
    e = api.expand(e) if expand else e
    return list(e.args) if e.kind == "add" else [e]


def _factors(e: Expr):
    return list(e.args) if e.kind == "mul" else [e]


def _split(g: Expr, x: Expr):
    """(product of the factors free of x, list of the factors that depend on x)."""
    const, dep = [], []
    for f in _factors(g):
        (dep if _has(f, x) else const).append(f)
    return _prod(const), dep


def _int(e: Expr):
    if isinstance(e, Expr) and e.kind == "number":
        m = _re.fullmatch(r"-?\d+", str(e))
        if m:
            return int(str(e))
    return None


def _lin(arg: Expr, x: Expr):
    """(c, d) with arg = c x + d, c and d free of x, or None."""
    if not _has(arg, x):
        return None
    try:
        cs = api.coefficients(api.expand(arg), x)
    except Exception:  # noqa: BLE001 - not a polynomial in x
        return None
    if any(k not in (0, 1) for k in cs):
        return None
    if any(_has(v, x) for v in cs.values()):
        return None
    return cs.get(1, api.number(0)), cs.get(0, api.number(0))


def _mono(f: Expr, x: Expr):
    """(base, exponent) of a power, (f, 1) otherwise."""
    if f.kind == "pow":
        return f.args[0], f.args[1]
    return f, _one()


def _is_call(f: Expr, *names) -> bool:
    return f.kind == "call" and f.name in names


def _orders_of(f: Expr):
    o = f.head.orders
    return list(o) if o else []


def _sample(e: Expr) -> Expr:
    """e with its free symbols replaced by distinct positive sample values (for sign decisions)."""
    fs = sorted(_core.free_symbols(e), key=str)
    return api.substitute(e, {v: api.number(2 + k) for k, v in enumerate(fs)}) if fs else e


def _num_parts(e: Expr):
    """(re, im) as floats of a closed-form expression at sample parameter values."""
    b = api.evaluate(_sample(e), backend="arb", digits=20)
    return float(b.real), float(b.imag)


def _is_zero(e: Expr) -> bool:
    zero = api.number(0)
    if e == zero or api.expand(e) == zero:
        return True
    try:                                     # a clearly nonzero value at a sample point proves it (skips a simplify search)
        re_, im_ = _num_parts(e)
        if abs(re_) + abs(im_) > 1e-8:
            return False
    except Exception:  # noqa: BLE001
        pass
    return api.simplify(e) == zero


def _prime_factors(n: int):
    out, p = {}, 2
    while p * p <= n and p < 100000:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        if n > 10 ** 9:
            raise ValueError("large")
        out[n] = out.get(n, 0) + 1
    return out


def _const_norm(e: Expr):
    """Normal form of a product of rationals, I, pi and square roots of such (Mathematica's: sqrt(2 pi)/2,
    sqrt(2/pi)), or None when the factor is not of that kind. Replaces a 1-2 ms simplify search by integer arithmetic."""
    from fractions import Fraction
    pr, pie, ipow, coef = {}, [Fraction(0)], [0], [Fraction(1)]

    def acc(f: Expr, m: Fraction) -> bool:
        if f.kind == "number":
            st = str(f)
            im = _re.fullmatch(r"(-?)(?:(\d+(?:/\d+)?) \* )?I", st)
            if im:                                   # (q I)^m = q^m I^m, integer m only
                if m.denominator != 1:
                    return False
                ipow[0] += int(m)
                q = Fraction(im.group(2) or 1)
                coef[0] *= q ** int(m)
                if im.group(1) and int(m) % 2:
                    coef[0] = -coef[0]
                return True
            if not _re.fullmatch(r"-?\d+(/\d+)?", st):
                return False
            q = Fraction(st)
            if q == 0:
                return False
            if q < 0:
                if m.denominator != 1:
                    return False
                if int(m) % 2:
                    coef[0] = -coef[0]
                q = -q
            if m.denominator == 1:
                coef[0] *= q ** int(m)
                return True
            for n, sg in ((q.numerator, 1), (q.denominator, -1)):
                for p_, k in _prime_factors(n).items():
                    pr[p_] = pr.get(p_, 0) + sg * k * m
            return True
        if f.kind == "constant" and str(f) == "pi":
            pie[0] += m
            return True
        if f.kind == "mul":
            return all(acc(a, m) for a in f.args)
        if f.kind == "pow" and f.args[1].kind == "number" and _re.fullmatch(r"-?\d+(/\d+)?", str(f.args[1])):
            return acc(f.args[0], m * Fraction(str(f.args[1])))
        return False
    try:
        if not acc(e, Fraction(1)):
            return None
    except (ValueError, ZeroDivisionError):
        return None
    c, rad = coef[0], 1
    for p_, ex in pr.items():
        fl = ex.numerator // ex.denominator
        fr = ex - fl
        if fr not in (0, Fraction(1, 2)):
            return None
        c *= Fraction(p_) ** fl
        if fr:
            rad *= p_
    pe = pie[0]
    if pe.denominator not in (1, 2):
        return None
    out = api.number(0) + _one()
    if pe.denominator == 2:
        sg = 1 if pe > 0 else -1
        j = int((abs(pe) - Fraction(1, 2)))
        out = out * api.pi ** (sg * j)
        inner = api.number(rad) * api.pi ** sg if rad != 1 else api.pi ** sg
        out = out / api.sqrt(api.pi) if (rad == 1 and sg < 0) else out * api.sqrt(inner)
    else:
        if pe != 0:
            out = out * api.pi ** int(pe)
        if rad != 1:
            out = out * api.sqrt(api.number(rad))
    k4 = ipow[0] % 4
    if k4 == 2:
        c = -c
    out = out * c.numerator / c.denominator if c.denominator != 1 else out * c.numerator
    if k4 in (1, 3):
        out = out * (api.I if k4 == 1 else -api.I)
    return out


def _simp(e: Expr) -> Expr:
    """simplify, with fast paths: rational functions (most Laplace pairs: the smallest of the rule's own form (kept on
    ties: (s + 1)^2 + 4 as Mathematica prints it), together and its factored form, 30 ms -> 1 ms) and a constant
    prefactor of pi, I and square roots (integer arithmetic)."""
    if e.kind == "mul":
        cs = [f for f in e.args if not _core.free_symbols(f)]
        rest = [f for f in e.args if _core.free_symbols(f)]
        if cs and rest:
            cn = _const_norm(_prod(cs))
            if cn is not None:
                r = _prod(rest)
                return cn * (r if _cheap_atom(r) else _simp(r))
    if e.kind == "call" and e.name == "piecewise" and len(e.args) == 3:
        return api.piecewise([(_simp(e.args[0]), e.args[1])], _simp(e.args[2]))
    if not _rational_function(e):
        r = _flat_simp(e)
        if r is not None:
            return r
    if _rational_function(e):
        t = api.together(e)
        n, d = api.numerator(t), api.denominator(t)
        best = min((e, api.expand(n) / api.factor(d)), key=api.leaf_count)
        f = api.factor(t)              # factored numerators only when clearly smaller ((s^2 - 4)/..., as Mathematica)
        return f if api.leaf_count(f) + 2 < api.leaf_count(best) else best
    return api.simplify(e)


def _linear_atom(e: Expr) -> bool:
    """numbers, symbols, abs/sign of those, sums and products of such (an exponent in normal form)."""
    if e.kind in ("number", "symbol", "constant"):
        return True
    if e.kind in ("add", "mul"):
        return all(_linear_atom(a) for a in e.args)
    if e.kind == "pow":
        return _int(e.args[1]) is not None and _linear_atom(e.args[0])
    return e.kind == "call" and e.name in ("abs", "sign") and _linear_atom(e.args[0])


def _cheap_atom(e: Expr) -> bool:
    """A product of symbols, abs, sign and exp(linear in those): nothing for the simplifier to do."""
    if e.kind == "mul":
        return all(_cheap_atom(a) for a in e.args)
    if e.kind == "pow":
        return _int(e.args[1]) is not None and _cheap_atom(e.args[0])
    if e.kind == "symbol":
        return True
    return e.kind == "call" and (e.name in ("abs", "sign") and _linear_atom(e.args[0]) or
                                 e.name == "exp" and _linear_atom(e.args[0]))


def _flat_simp(e: Expr):
    """Rational-function simplification of an expression whose only transcendental parts are exp, abs, sign, sin,
    cos and Gamma of linear arguments, and pi (each one treated as a symbol), or None. Covers the residue sums
    of Fourier transforms and the table results of Mellin transforms."""
    back, seen = {}, {}

    def atom(f: Expr) -> Expr:
        k = str(f)
        if k not in seen:
            seen[k] = api.symbol("wsC" + str(len(seen)))
            back[seen[k]] = f
        return seen[k]

    def rep(f: Expr) -> Expr:
        if f.kind in ("number", "symbol"):
            return f
        if f.kind == "constant" or (f.kind in ("pow", "call") and not _core.free_symbols(f)):
            return atom(f)                         # pi, sqrt(pi), ...
        if f.kind == "add":
            return reduce(lambda x_, y_: x_ + y_, [rep(a) for a in f.args])
        if f.kind == "mul":
            return _prod(rep(a) for a in f.args)
        if f.kind == "pow" and _int(f.args[1]) is not None:
            return rep(f.args[0]) ** f.args[1]
        if f.kind == "call" and f.name in _FLAT_CALLS and len(f.args) == 1 and _linear_atom(f.args[0]):
            return atom(f)
        raise _NoRule()
    try:
        g = rep(e)
    except _NoRule:
        return None
    if not _rational_function(g):
        return None
    r = _simp(g)
    return api.substitute(r, back) if back else r


_FLAT_CALLS = ("exp", "abs", "sign", "sin", "cos", "Gamma")


def _rational_function(e: Expr) -> bool:
    if e.kind in ("number", "symbol"):
        return True
    if e.kind in ("add", "mul"):
        return all(_rational_function(a) for a in e.args)
    if e.kind == "pow":
        return _int(e.args[1]) is not None and _rational_function(e.args[0])
    return False


def _tidy(e: Expr) -> Expr:
    """Cheap normal form first (expand, exp to trig); the full simplifier only when radicals or I survive."""
    from .trig import exp_to_trig
    e = api.expand(exp_to_trig(api.expand(e)))
    if _re.search(r"sqrt|I\b|\^\(", str(e)):
        return api.simplify(e)
    return e


def _unabs(n: Expr):
    """abs(x) -> x and sqrt(x^2) -> x (the sum over the two roots is even in the branch of the square root)."""
    if _is_call(n, "abs"):
        return n.args[0]
    if n.kind == "pow" and n.args[1] == api.rational(1, 2) and n.args[0].kind == "pow" and _int(n.args[0].args[1]) == 2:
        return n.args[0].args[0]
    return None


def _reduce_trig(e: Expr) -> Expr:
    if not _re.search(r"\b(sin|cos|sinh|cosh)\(", str(e)):
        return e
    from .trig import trig_reduce
    return trig_reduce(e)


def _re_part(c: Expr) -> Expr:
    r = api.simplify(api.re(c))
    return r


def _imag_coeff(lam: Expr):
    """c with lam = I c and c free of I, or None."""
    c = api.expand(lam / api.I)
    if _re.search(r"(?<![A-Za-z0-9_])I(?![A-Za-z0-9_])", str(c)):
        return None
    return c


def _map(e: Expr, fn):
    """Bottom-up rebuild with fn(node) -> replacement or None."""
    if not e.args:
        return e
    new = [_map(a, fn) for a in e.args]
    node = e if all(a is b or a == b for a, b in zip(e.args, new)) else api.rebuild(e, new)
    r = fn(node)
    return node if r is None else r


# ------------------------------------------------------------------------------------------------ residues

def _quad_roots(q: Expr, s: Expr):
    c = api.coefficients(api.expand(q), s)
    a, b, c0 = c.get(2, api.number(0)), c.get(1, api.number(0)), c.get(0, api.number(0))
    disc = api.expand(b * b - 4 * a * c0)
    if _num_parts(disc)[0] < 0:                  # D = i sqrt(-disc); the sum over both roots is even in D
        sq = api.sqrt(-disc)
        d = api.I * (sq if disc.kind == "number" else _map(api.simplify(sq), _unabs))
    else:
        d = api.sqrt(disc)
    return (-b + d) / (2 * a), (-b - d) / (2 * a)


def _pole_summand(A: Expr, q: Expr, k: int, s: Expr, lam: Expr, z: Expr) -> Expr:
    """Res_{s=z} A(s) exp(lam s) / q(s)^k divided by exp(lam z), for a root z of q: the coefficient of u^(k-1)
    in A(z+u) exp(lam u) / Q(u)^k, Q(u) = q(z+u)/u = sum_j q^(j)(z)/j! u^(j-1)."""
    u = api.symbol("wsU")
    deg = api.degree(q, s)
    Q = api.number(0)
    fact = 1
    for j in range(1, deg + 1):
        fact *= j
        Q = Q + api.substitute(api.diff(q, s, j), {s: z}) / fact * u ** (j - 1)
    g = api.substitute(A, {s: z + u}) * api.exp(lam * u) / Q ** k
    if k > 1:
        g = api.diff(g, u, k - 1)
    kf = 1
    for j in range(2, k):
        kf *= j
    return api.substitute(g, {u: api.number(0)}) / kf


def _roots_sum(summand: Expr, q: Expr, s: Expr, lam: Expr, z: Expr, half=None) -> Expr:
    """Sum over the roots of q of summand(z) exp(lam z); half = 'upper'/'lower' keeps one half plane."""
    deg = api.degree(q, s)
    f = summand * api.exp(lam * z)
    if deg == 1:
        cs = api.coefficients(api.expand(q), s)
        root = -cs.get(0, api.number(0)) / cs[1]
        if half is not None:
            im = _num_parts(root)[1]
            if abs(im) < 1e-12:
                raise UnsupportedDomainError("pole on the real axis (principal value / delta terms are not supported)")
            if (im > 0) != (half == "upper"):
                return api.number(0)
        return api.substitute(f, {z: root})
    if deg == 2:
        r1, r2 = _quad_roots(q, s)
        out = api.number(0)
        for r in (r1, r2):
            if half is not None:
                im = _num_parts(r)[1]
                if abs(im) < 1e-12:
                    raise UnsupportedDomainError("pole on the real axis (principal value / delta terms are not supported)")
                if (im > 0) != (half == "upper"):
                    continue
            out = out + api.substitute(f, {z: r})
        return out
    if half is not None:                         # explicit roots (radicals or root objects), half plane by sign of Im
        from .algebraic import roots as _alg_roots
        out = api.number(0)
        try:
            rts = [r for r, _m in _alg_roots(q, s)]
        except Exception as err:  # noqa: BLE001
            raise UnsupportedDomainError("fourier_transform: poles of a degree >= 3 factor with parameters") from err
        for r in rts:
            im = _num_parts(r)[1]
            if abs(im) < 1e-12:
                raise UnsupportedDomainError("pole on the real axis (principal value / delta terms are not supported)")
            if (im > 0) == (half == "upper"):
                out = out + api.substitute(f, {z: r})
        return out
    from .rootsum import root_sum
    return root_sum(api.substitute(q, {s: z}), f, z)


def _den_factors(D: Expr, s: Expr):
    """(constant, [(q, k)]) with D = constant * prod q^k, q irreducible over Q (non-constant in s)."""
    fd = api.factor(D)
    const, items = [], []
    for f in _factors(fd):
        if not _has(f, s):
            const.append(f)
            continue
        base, ex = _mono(f, s)
        k = _int(ex)
        if k is None or k < 1:
            raise _NoRule()
        items.append((base, k))
    return _prod(const), items


def _poly_coeffs(P: Expr, s: Expr):
    return api.coefficients(api.expand(P), s)


def _is_rational(R: Expr, s: Expr) -> bool:
    try:
        R = api.together(R)
        N, D = api.numerator(R), api.denominator(R)
        _poly_coeffs(N, s)
        _poly_coeffs(D, s)
        return True
    except Exception:  # noqa: BLE001
        return False


def _residue_sum(R: Expr, s: Expr, lam: Expr, half=None, polydelta=None) -> Expr:
    """sum of the residues of R(s) exp(lam s) over the poles of the rational function R (restricted to a half
    plane for Fourier); polydelta(coefficients) receives the polynomial part."""
    z = api.symbol("wsZ")
    total = api.number(0)
    R = api.together(R)
    N, D = api.numerator(R), api.denominator(R)
    if not _has(D, s):
        if polydelta is None:
            raise _NoRule()
        return polydelta(_poly_coeffs(N, s), D)
    for term in _terms(api.apart(R, s), expand=False):
        Nt, Dt = api.numerator(term), api.denominator(term)
        if not _has(Dt, s):
            if polydelta is None:
                raise _NoRule()
            total = total + polydelta(_poly_coeffs(Nt, s), Dt)
            continue
        c, items = _den_factors(Dt, s)
        for i, (q, k) in enumerate(items):
            rest = c * _prod(b ** kk for j, (b, kk) in enumerate(items) if j != i)
            A = Nt / rest
            total = total + _roots_sum(_pole_summand(A, q, k, s, lam, z), q, s, lam, z, half)
    return total


# ------------------------------------------------------------------------------------------------ Laplace

# ------------------------------------------------------------------------------------------------ series kernels

_KERNELS = ("besselJ", "besselI", "sin", "cos", "sinh", "cosh", "erf", "erfc", "erfi", "exp")


def _power_arg(f: Expr, x: Expr, symbolic: bool = False):
    """(w, m) with f = w x^m (m a rational number, or any exponent free of x when symbolic; w free of x;
    parameters positive), or None."""
    if not _has(f, x):
        return f, api.number(0)
    from .calculus import power_expand
    try:
        m = api.together(power_expand(x * api.diff(f, x) / f))
    except Exception:  # noqa: BLE001
        return None
    if _frac(m) is None and not (symbolic and not _has(m, x)):
        return None
    w = power_expand(f / x ** m)
    if _has(w, x):
        w = api.together(w)
        if _has(w, x):
            return None
    return w, m


def _sqrt_pair(arg: Expr, t: Expr):
    """(a, k) with arg = a sqrt(t) + k / (2 sqrt(t)), a and k free of t and nonzero, or None."""
    from .calculus import power_expand
    e = api.expand(power_expand(arg))
    if e.kind != "add" or len(e.args) != 2:
        return None
    got = {}
    for term in e.args:
        pa = _power_arg(term, t)
        if pa is None or _frac(pa[1]) not in (_frac(api.rational(1, 2)), _frac(api.rational(-1, 2))):
            return None
        got[str(pa[1])] = pa[0]
    if set(got) != {"1/2", "-1/2"}:
        return None
    return got["1/2"], 2 * got["-1/2"]


def _pfq_kernel(k: Expr, w: Expr, m: Expr):
    """(c, beta, A, B, lam, M) with k = c t^beta pFq(A; B; lam t^M) for the kernel k whose argument is w t^m
    (DLMF 10.16.9, 10.39.9, 4.14, 7.11.4), or None."""
    half, name = api.rational(1, 2), k.name
    sg = 1 if name in ("besselI", "cosh", "sinh", "erfi") else -1
    if name in ("besselJ", "besselI"):
        nu = k.args[0]
        n = _int(nu)
        c = _one()
        if n is not None and n < 0:
            nu, c = api.number(-n), (api.number(-1) ** n if name == "besselJ" else _one())
        return c * (w / 2) ** nu / api.gamma(nu + 1), m * nu, [], [nu + 1], sg * w ** 2 / 4, 2 * m
    if name in ("cos", "cosh"):
        return _one(), api.number(0), [], [half], sg * w ** 2 / 4, 2 * m
    if name in ("sin", "sinh"):
        return w, m, [], [api.rational(3, 2)], sg * w ** 2 / 4, 2 * m
    if name in ("erf", "erfi"):
        return 2 * w / api.sqrt(api.pi), m, [half], [api.rational(3, 2)], sg * w ** 2, 2 * m
    return None


def _cancel_params(upper, lower):
    """Equal upper and lower parameters removed (not a non-positive integer: there the series is truncated)."""
    upper, lower = list(upper), list(lower)
    for a in list(upper):
        for b in lower:
            if api.together(a - b) == api.number(0):
                v = _frac(a)
                if v is not None and v <= 0 and v.denominator == 1:
                    continue
                upper.remove(a)
                lower.remove(b)
                break
    return upper, lower


def _pfq_closed(upper, lower, z: Expr, pref: Expr, x: Expr, M: int) -> Expr:
    """pref * pFq(upper; lower; z), z = lam / x^M (or lam x^M): closed forms for 0F0 and 1F0 written with
    powers of x^M - lam, the hypergeometric special cases otherwise (a pFq head when none applies)."""
    upper, lower = _cancel_params(upper, lower)
    if not upper and not lower:
        return pref * api.exp(z)
    if len(upper) == 1 and not lower:
        a = upper[0]
        zx = api.together(z * x ** M)
        if not _has(zx, x):                           # (1 - lam/x^M)^(-a) = (x^M - lam)^(-a) x^(M a)
            return pref * x ** (M * a) * (x ** M - zx) ** (-a)
        return pref * (1 - z) ** (-a)
    from .hypergeom.special import simplify as _hsimp
    p, q = len(upper), len(lower)
    if (p, q) == (1, 1):
        for a_, b_, z_, f_ in ((upper[0], lower[0], z, _one()), (api.together(lower[0] - upper[0]), lower[0], -z, api.exp(z))):
            r = _erf_1f1(a_, b_, z_)
            if r is not None:
                return pref * f_ * r
    if (p, q) == (0, 1):
        h = api.hypergeometric0F1(lower[0], z)
    elif (p, q) == (1, 1):
        h = api.hypergeometric1F1(upper[0], lower[0], z)
    elif (p, q) == (2, 1):
        h = api.hypergeometric2F1(upper[0], upper[1], lower[0], z)
    else:
        h = api.hypergeometricPFQ(list(upper), list(lower), z)
    try:
        h = _hsimp(h)
        if (p, q) == (1, 1) and _has_hyper(h):           # Kummer: 1F1(a; b; z) = exp(z) 1F1(b - a; b; -z)
            k = _hsimp(api.hypergeometric1F1(lower[0] - upper[0], lower[0], -z))
            if not _has_hyper(k):
                h = api.exp(z) * k
    except Exception:  # noqa: BLE001 - keep the head
        pass
    return pref * _expint_elementary(h)


def _erf_1f1(a: Expr, b: Expr, z: Expr):
    """1F1(a; b; z) with a - 1/2 and b - 3/2 integers: F(1/2; 3/2; z) = sqrt(pi) erf(u)/(2 u) (z = -u^2; erfi for
    z = u^2) and its contiguous relatives r0 F + r1 z F' (hypergeom.shifts, Gauss's contiguity relations), else None."""
    fa, fb = _frac(a), _frac(b)
    if fa is None or fb is None or fa.denominator != 2 or fb.denominator != 2:
        return None
    from .calculus import power_expand
    zv = api.symbol("wsZ")
    neg = _num_parts(z)[0] < 0
    u = api.sqrt(-zv) if neg else api.sqrt(zv)
    base = api.sqrt(api.pi) * (api.erf(u) if neg else api.erfi(u)) / (2 * u)
    sa, sb = int(fa - fa.__class__(1, 2)), int(fb - fb.__class__(3, 2))
    if (sa, sb) == (0, 0):
        val = base
    else:
        from .hypergeom.declare import hyper_family
        from .hypergeom.shifts import hyper_shift_reduce
        try:
            red = hyper_shift_reduce(hyper_family([api.rational(1, 2)], [api.rational(3, 2)], zv), (sa, sb), certify=False)
        except Exception:  # noqa: BLE001
            return None
        r0, r1 = red.coefficients
        val = r0 * base + r1 * zv * api.diff(base, zv)
    return power_expand(api.substitute(val, {zv: z}))


def _has_hyper(e: Expr) -> bool:
    return "hypergeometric" in str(e)


def _expint_elementary(e: Expr) -> Expr:
    """expIntegralE(-n, z) for an integer n >= 0 as n! exp(-z) sum_k z^(k-n-1)/k! (DLMF 8.19.7)."""
    for node in _core.find_calls(e, "expIntegralE") if hasattr(_core, "find_calls") else _calls(e, "expIntegralE"):
        n = _int(node.args[0])
        if n is None or n > 0:
            continue
        n, z = -n, node.args[1]
        val = math.factorial(n) * api.exp(-z) * sum((z ** (k - n - 1) / math.factorial(k) for k in range(n + 1)), api.number(0))
        e = api.replace(e, node, val)
    return e


def _calls(e: Expr, name: str):
    out, stack, seen = [], [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call" and n.name == name:
            out.append(n)
        stack.extend(n.args)
    return out


def _bessel_k_closed(nu: Expr, z: Expr, pref: Expr) -> Expr:
    """pref * K_nu(z), elementary for half-integer nu (DLMF 10.49.12)."""
    v = _frac(nu)
    if v is not None and v.denominator == 2:
        n = int(abs(v) - v.__class__(1, 2))
        ser = sum((api.rational(math.factorial(n + k), math.factorial(k) * math.factorial(n - k)) / (2 * z) ** k
                   for k in range(n + 1)), api.number(0))
        return pref * api.sqrt(api.pi / (2 * z)) * api.exp(-z) * ser
    return pref * api.besselK(nu, z)


class _Lap:
    def __init__(self, t: Expr, s: Expr):
        self.t, self.s = t, s
        self.sig = []            # abscissas of convergence: Re s > sigma
        self.extra = []          # further conditions
        self.keep = False        # the table result is already in its final form

    def norm(self, f: Expr):
        """pow(base free of t, exponent in t) -> exp(exponent log base)."""
        t = self.t
        if f.kind == "pow" and not _has(f.args[0], t) and _has(f.args[1], t):
            return api.exp(f.args[1] * api.log(f.args[0]))
        if f.kind == "pow" and f.args[0].kind == "mul" and _has(f.args[0], t) and not _has(f.args[1], t):
            c, dep = _split(f.args[0], t)                    # (c u)^p = c^p u^p for a positive constant c
            if c.kind == "number" and _num_parts(c)[0] > 0:
                return c ** f.args[1] * _prod(dep) ** f.args[1]
        return f

    def lap(self, f: Expr) -> Expr:
        out = api.number(0)
        q = self.over_t(f)
        if q is not None:
            return q
        for g in _terms(f):
            out = out + self.term(g)
        return out

    def over_t(self, f: Expr):
        """P(t) / t with P a sum: the integral of L[P] over (s, oo) taken for the whole sum (each term alone may
        diverge: (exp(-t) - exp(-2 t)) / t = log((s + 2) / (s + 1)))."""
        t, s = self.t, self.s
        if f.kind != "mul":
            return None
        inv = [i for i, g in enumerate(f.args) if g.kind == "pow" and g.args[0] == t and _int(g.args[1]) == -1]
        if len(inv) != 1:
            return None
        P = api.expand(_prod(g for i, g in enumerate(f.args) if i != inv[0]))
        if P.kind != "add" or not _has(P, t):
            return None
        sg = api.symbol("wsSig")
        sub = _Lap(t, sg)
        F = sub.lap(P)
        self.sig += sub.sig
        self.extra += sub.extra
        try:
            val = _integrate(F, sg, s, api.oo)
        except Exception as err:  # noqa: BLE001
            raise UnsupportedDomainError(f"laplace_transform: the integral of the transform of {P} over (s, oo) is not decided") from err
        return api.simplify(val)

    def term(self, g: Expr) -> Expr:
        c, dep = _split(g, self.t)
        if not dep:
            self.sig.append(api.number(0))
            return c / self.s
        if len(dep) == 1 and _is_call(dep[0], "rootSum"):          # linearity over the roots
            from .rootsum import root_sum
            p_, form, z_ = dep[0].args
            return c * root_sum(p_, self.lap(form), z_)
        fs = []
        for f in dep:
            f = self.norm(f)
            if f.kind == "mul":                              # norm may return a product
                c2, d2 = _split(f, self.t)
                c = c * c2
                fs += d2
            else:
                fs.append(f)
        return c * self.core(fs)

    def core(self, fs) -> Expr:
        t, s = self.t, self.s
        if not fs:
            self.sig.append(api.number(0))
            return 1 / s
        # theta factors
        for i, f in enumerate(fs):
            if _is_call(f, *_THETA):
                ln = _lin(f.args[0], t)
                if ln is None:
                    break
                c, d = ln
                a = -d / c
                rest = fs[:i] + fs[i + 1:]
                if _int(c) is None and c.kind != "number" or (c.kind == "number" and _num_parts(c)[0] <= 0):
                    break
                sa = _num_parts(a)[0]
                if sa <= 0:
                    return self.core(rest)
                if len(rest) == 1 and rest[0].kind == "pow" and _frac(rest[0].args[1]) == _frac(api.rational(-1, 2)) \
                        and _is_zero(rest[0].args[0] - (t ** 2 - a ** 2)):
                    self.sig.append(api.number(0))     # theta(t - a) / sqrt(t^2 - a^2): K_0(a s)
                    return api.besselK(0, a * s)
                shifted = api.substitute(_prod(rest), {t: t + a}) if rest else _one()
                return api.exp(-a * s) * self.lap(shifted)
        for i, f in enumerate(fs):
            if _is_call(f, "diracDelta"):
                ln = _lin(f.args[0], t)
                if ln is None:
                    break
                c, d = ln
                a = -d / c
                n = (_orders_of(f) or [0])[0]
                rest = _prod(fs[:i] + fs[i + 1:])
                if _num_parts(a)[0] < 0:
                    return api.number(0)
                h = rest * api.exp(-s * t)
                if n:
                    h = api.diff(h, t, n) * (-1) ** n
                self.sig.append(api.number(0))
                return api.substitute(h, {t: a}) / api.modulus(c) / c ** n
        # exponentials: shift in s
        for i, f in enumerate(fs):
            if _is_call(f, "exp"):
                ln = _lin(f.args[0], t)
                if ln is None:
                    continue
                c, d = ln
                rest = fs[:i] + fs[i + 1:]
                n0 = len(self.sig)
                F = self.core(rest)
                re_c = _re_part(c)
                for j in range(n0, len(self.sig)):
                    self.sig[j] = self.sig[j] + re_c
                return api.substitute(F, {s: s - c}) * api.exp(d)
        if len(fs) == 1:
            r = self.table(fs[0])
            if r is not None:
                return r
        # t^n h and h / t^n
        for i, f in enumerate(fs):
            base, ex = _mono(f, t)
            n = _int(ex)
            if base == t and n is not None and n >= 1 and len(fs) > 1:
                F = self.core(fs[:i] + fs[i + 1:])
                return (-1) ** n * api.diff(F, s, n)
            if base == t and n == -1 and len(fs) == 2:          # sin(w t) / t, sinh(w t) / t: arctan, arctanh
                o = fs[1 - i]
                ln = _lin(o.args[0], t) if _is_call(o, "sin", "sinh") and len(o.args) == 1 else None
                if ln is not None and ln[1] == api.number(0) and _num_parts(ln[0])[0] > 0 and ln[0].kind == "number":
                    self.sig.append(api.number(0) if o.name == "sin" else ln[0])
                    return api.pi / 2 - api.atan(s / ln[0]) if o.name == "sin" else api.atanh(ln[0] / s)
            if base == t and n is not None and n <= -1 and len(fs) > 1:
                rest = fs[:i] + fs[i + 1:] + ([t ** (n + 1)] if n < -1 else [])
                sg = api.symbol("wsSig")
                sub = _Lap(t, sg)
                F = sub.core(rest)
                self.sig += [x for x in sub.sig]
                try:
                    return api.simplify(_integrate(F, sg, s, api.oo))
                except Exception:  # noqa: BLE001
                    break
        # derivatives of undefined functions
        for i, f in enumerate(fs):
            if f.kind == "call" and not f.head.is_builtin and f.name not in ("diracDelta",) + _THETA and len(f.args) == 1 \
                    and f.args[0] == t and len(fs) == 1:
                n = (_orders_of(f) or [0])[0]
                base = api.function(f.name, 1)(t)
                out = s ** n * _LAPLACE(base, t, s)
                for k in range(n):
                    iv = api.substitute(api.diff(base, t, k), {t: api.number(0)}) if k else base.head(api.number(0))
                    out = out - s ** (n - 1 - k) * iv
                return out
        for f in fs:
            if _is_call(f, "convolution") and len(fs) == 1 and f.args[2] == t:
                return self.lap(f.args[0]) * self.lap(f.args[1])
        # power-law arguments: t^a exp(-b/t), erfc(c/sqrt(t)), and series kernels (Bessel, trig, erf of c t^m)
        r = self.kernel(fs)
        if r is not None:
            return r
        # products with trigonometric / hyperbolic factors: exponentials, then the shift rule
        if any(_trig_like(f) for f in fs):
            from .trig import trig_to_exp
            g = api.expand(trig_to_exp(_prod(fs)))
            if g != _prod(fs):
                return self.lap(g)
        return self.fallback(_prod(fs))

    def table(self, f: Expr):
        t, s = self.t, self.s
        zero = api.number(0)
        base, ex = _mono(f, t)
        if base == t and not _has(ex, t):
            n = _int(ex)
            self.sig.append(zero)
            if n is not None and n >= 0:
                return api.factorial(n) / s ** (n + 1) if hasattr(api, "factorial") else api.gamma(n + 1) / s ** (n + 1)
            if n is not None:                      # t^(-1), t^(-2): not integrable at 0
                raise UnsupportedDomainError(f"laplace_transform: the integral of {f} exp(-s t) diverges at t = 0")
            self.extra.append(api.gt(api.re(ex), api.number(-1)))
            return api.gamma(ex + 1) / s ** (ex + 1)
        if f.kind == "call" and len(f.args) >= 1:
            name = f.name
            if name in _TRIG + _HYP and len(f.args) == 1:
                ln = _lin(f.args[0], t)
                if ln is not None:
                    w, d = ln
                    if d == zero:
                        sg = api.modulus(api.im(w)) if name in _TRIG else api.modulus(api.re(w))
                        self.sig.append(sg if not w.is_number else api.number(0) if name in _TRIG else api.modulus(w))
                        den = s ** 2 + w ** 2 if name in _TRIG else s ** 2 - w ** 2
                        return {"sin": w / den, "cos": s / den, "sinh": w / den, "cosh": s / den}[name]
                    # phase: expand sin(wt + d)
                    wt = w * t
                    cs, sn = (api.cos, api.sin) if name in _TRIG else (api.cosh, api.sinh)
                    if name == "sin":
                        g = api.sin(wt) * api.cos(d) + api.cos(wt) * api.sin(d)
                    elif name == "cos":
                        g = api.cos(wt) * api.cos(d) - api.sin(wt) * api.sin(d)
                    elif name == "sinh":
                        g = api.sinh(wt) * api.cosh(d) + api.cosh(wt) * api.sinh(d)
                    else:
                        g = api.cosh(wt) * api.cosh(d) + api.sinh(wt) * api.sinh(d)
                    return self.lap(g)
            if name in ("besselJ", "besselI") and len(f.args) == 2 and not _has(f.args[0], t):
                ln = _lin(f.args[1], t)
                if ln is not None and ln[1] == zero:
                    nu, w = f.args[0], ln[0]
                    r = api.sqrt(s ** 2 + w ** 2) if name == "besselJ" else api.sqrt(s ** 2 - w ** 2)
                    self.sig.append(zero if name == "besselJ" else api.modulus(w))
                    if nu == zero:
                        return 1 / r
                    self.keep = _int(nu) is not None and _int(nu) >= 1
                    return (r - s) ** nu / (w ** nu * r) if name == "besselJ" else (s - r) ** nu / (w ** nu * r)
            if name == "erf" and len(f.args) == 1:
                ln = _lin(f.args[0], t)
                if ln is not None and ln[1] == zero:
                    w = ln[0]
                    self.sig.append(zero)
                    return api.exp(s ** 2 / (4 * w ** 2)) * api.erfc(s / (2 * w)) / s
            if name == "erfc" and len(f.args) == 1:
                ln = _lin(f.args[0], t)
                if ln is not None and ln[1] == zero:
                    w = ln[0]
                    self.sig.append(zero)
                    return 1 / s - api.exp(s ** 2 / (4 * w ** 2)) * api.erfc(s / (2 * w)) / s
            if name == "log" and len(f.args) == 1 and f.args[0] == t:
                self.sig.append(zero)
                return -(api.EulerGamma + api.log(s)) / s
            if name == "besselY" and f.args[0] == zero:      # -2 asinh(s/w) / (pi sqrt(s^2 + w^2)), Erdelyi 4.14 (6)
                ln = _lin(f.args[1], t)
                if ln is not None and ln[1] == zero:
                    w = ln[0]
                    self.sig.append(zero)
                    return -2 * api.asinh(s / w) / (api.pi * api.sqrt(s ** 2 + w ** 2))
        if f.kind == "pow" and _is_call(f.args[0], "log") and f.args[0].args[0] == t and _int(f.args[1]) == 2:
            self.sig.append(zero)                     # ((gamma + log s)^2 + pi^2/6) / s
            return ((api.EulerGamma + api.log(s)) ** 2 + api.pi ** 2 / 6) / s
        return None

    def kernel(self, fs):
        """Factors c t^gamma times one kernel with a power argument w t^m (Mellin-Barnes class with a single
        series, Adamchik-Marichev 1990):

        * exp(-b / t): 2 (b/s)^(nu/2) K_nu(2 sqrt(b s)), nu = gamma + 1 (elementary for half-integer nu);
        * erfc(c / sqrt(t)), erf(c / sqrt(t)) alone: exp(-2 c sqrt(s)) / s and its complement;
        * a kernel c t^beta pFq(A; B; lam t^M) (Bessel J/I, sin, cos, sinh, cosh, erf, erfi, M a positive integer):
          term by term, c Gamma(g + 1) s^(-g-1) (p+M)Fq(A, (g+1)/M, ..., (g+M)/M; B; lam M^M / s^M), g = gamma + beta,
          when that series converges (p + M <= q + 1), then closed by the hypergeometric special cases."""
        t, s = self.t, self.s
        c, gam, kern = _one(), api.number(0), []
        for f in fs:
            if f.kind == "call" and f.name in _KERNELS:
                kern.append(f)
                continue
            pa = _power_arg(f, t, symbolic=True)
            if pa is None:
                return None
            c, gam = c * pa[0], gam + pa[1]
        if len(kern) != 1:
            return None
        k = kern[0]
        arg = k.args[-1]
        if k.name == "erfc" and gam == api.number(0):
            two = _sqrt_pair(arg, t)
            if two is not None:                       # erfc(a sqrt(t) + k/(2 sqrt(t))), A-S 29.3.89
                a_, k_ = two
                r = api.sqrt(s + a_ ** 2)
                self.sig.append(-a_ ** 2 if _frac(a_) is not None else api.number(0))
                return c * api.exp(-a_ * k_) * api.exp(-k_ * r) / (r * (r + a_))
        pa = _power_arg(arg, t)
        if pa is None:
            return None
        w, m = pa
        gv0 = _frac(gam)
        if m == 1 and k.name in _TRIG + _HYP + ("besselJ", "besselI") and gv0 is not None and gv0.denominator == 1:
            return None                               # the table, t^n rule and exponential shift do these
        half = api.rational(1, 2)
        zero = api.number(0)
        if k.name == "exp":
            if m != -1 or _num_parts(w)[0] >= 0:
                return None
            from .calculus import power_expand
            b, nu = -w, gam + 1                       # t^gamma exp(-b/t)
            self.sig.append(zero)
            return c * power_expand(_bessel_k_closed(nu, 2 * api.sqrt(b * s), 2 * (b / s) ** (nu / 2)))
        if k.name in ("erf", "erfc") and m == -half:
            if gam != zero or _num_parts(w)[0] <= 0:
                return None
            self.sig.append(zero)
            tail = api.exp(-2 * w * api.sqrt(s)) / s
            return c * (tail if k.name == "erfc" else 1 / s - tail)
        if k.name == "erfc":                          # erfc = 1 - erf
            return self.core([t ** gam] if gam != zero else []) * c - c * self.kernel([t ** gam, api.erf(arg)] if gam != zero else [api.erf(arg)])
        rep = _pfq_kernel(k, w, m)
        if rep is None:
            return None
        c2, beta, A, B, lam, M = rep
        M_ = _frac(M)
        if M_ is None or M_.denominator != 1 or M_ <= 0 or len(A) + int(M_) > len(B) + 1:
            return None
        Mi = int(M_)
        g = api.together(gam + beta)
        gv = _frac(g)
        if gv is not None and gv <= -1:
            return None
        if gv is None:
            self.extra.append(api.gt(api.re(g), api.number(-1)))
        upper = list(A) + [api.together((g + 1 + j) / Mi) for j in range(Mi)]
        z = lam * api.number(Mi) ** Mi / s ** Mi
        growth = k.name in ("besselI", "sinh", "cosh") and Mi > 1      # exp(w t) growth
        self.sig.append(api.modulus(w) if growth else zero)
        return c * c2 * api.gamma(g + 1) * _pfq_closed(upper, list(B), z, s ** (-g - 1), s, Mi)

    def fallback(self, g: Expr) -> Expr:
        t, s = self.t, self.s
        try:
            val = _integrate(g * api.exp(-s * t), t, api.number(0), api.oo)
        except Exception as err:  # noqa: BLE001
            raise UnsupportedDomainError(f"laplace_transform: no rule and no closed-form integral for {g}") from err
        if val.kind == "call" and val.name == "piecewise" and len(val.args) == 3:
            self.extra.append(val.args[1])
            return val.args[0]
        return val


def _trig_like(f: Expr, hyper: bool = True) -> bool:
    if f.kind == "pow" and _int(f.args[1]) is not None and _int(f.args[1]) > 0:
        f = f.args[0]
    return _is_call(f, *(_TRIG + _HYP if hyper else _TRIG))


def _laplace_cond(st: _Lap, s: Expr):
    conds = list(st.extra)
    nums = [x for x in st.sig if x.kind == "number"]
    sym = [x for x in st.sig if x.kind != "number"]
    sigs = sym
    if nums:
        sigs = sigs + [max(nums, key=lambda x: _num_parts(x)[0])]
    seen = []
    for x in sigs:
        if x not in seen:
            seen.append(x)
    conds = [api.gt(api.re(s), x) for x in seen] + conds
    return api.and_(*conds) if conds else api.true


def laplace_transform(f, t, s, conditions: bool = False):
    """The Laplace transform int_0^oo f(t) exp(-s t) dt (Mathematica's LaplaceTransform).

    ``conditions=True`` returns ``(F, condition)`` with the region of convergence."""
    f, t, s = _e(f), _e(t), _e(s)
    st = _Lap(t, s)
    F = st.lap(f)
    if not (st.keep and f.kind == "call"):                  # (sqrt(s^2 + w^2) - s)^n / (w^n sqrt(s^2 + w^2)) stays factored, as Mathematica
        F = _simp(F)
    return (F, _laplace_cond(st, s)) if conditions else F


def _inverse_rational(R: Expr, s: Expr, t: Expr):
    """(delta part, smooth part) of the inverse Laplace transform of the rational function R."""
    deltas = []

    def polydelta(cs, D):
        for j, c in cs.items():
            deltas.append(c / D * (dirac_delta(t) if j == 0 else api.diff(dirac_delta(t), t, j)))
        return api.number(0)
    smooth = _residue_sum(R, s, t, None, polydelta)
    return sum(deltas, api.number(0)), _reduce_trig(_tidy(smooth))


def _exp_shift(fs, s):
    """Split the factors into (a, constant, rest) with exp(-a s + d) factors collected."""
    a, d, rest = api.number(0), api.number(0), []
    for f in fs:
        if _is_call(f, "exp"):
            ln = _lin(f.args[0], s)
            if ln is not None:
                a, d = a - ln[0], d + ln[1]
                continue
        rest.append(f)
    return a, d, rest


def _sqrt_param(r2: Expr) -> Expr:
    """sqrt(r2), with sqrt(a^2) = a (parameters are positive, as everywhere in this module)."""
    return r2.args[0] if r2.kind == "pow" and _int(r2.args[1]) == 2 else api.sqrt(r2)


def _bessel_n_form(F: Expr, s: Expr, t: Expr):
    """c (sqrt(s^2 + w^2) - s)^n / sqrt(s^2 + w^2) (n >= 1): c w^n J_n(w t), Erdelyi 1954, 4.14."""
    c, dep = _split(F, s)
    if len(dep) != 2:
        return None
    b = n = None
    for f in dep:
        if f.kind == "pow" and _frac(f.args[1]) is not None and str(f.args[1]) == "-1/2":
            b = f.args[0]
        elif f.kind == "pow" and _int(f.args[1]) is not None and _int(f.args[1]) >= 2 and f.args[0].kind == "add":
            n, base = _int(f.args[1]), f.args[0]
        elif f.kind == "add":
            n, base = 1, f
    if b is None or n is None:
        return None
    ln = _poly_coeffs(b, s) if _is_rational(b, s) else None
    if ln is None or set(ln) != {0, 2} or ln[2] != api.number(1):
        return None
    if _is_zero(base - (api.sqrt(b) - s)):
        w = _sqrt_param(ln[0])
        return c * w ** n * api.besselJ(n, w * t)
    return None


def _inverse_term(g: Expr, s: Expr, t: Expr) -> Expr:
    c, dep = _split(g, s)
    a, d, rest = _exp_shift(dep, s)
    R = _prod(rest)
    special = False
    if not _has(R, s):
        dpart, val = R * dirac_delta(t), api.number(0)
    elif _is_rational(R, s):
        dpart, val = _inverse_rational(R, s, t)
    else:
        dpart, val = api.number(0), _inverse_table(R, s, t)
        if val is None:
            val = _inverse_closed(R, s, t)            # already in final form (no simplifier call)
        if val is None:
            val = _inverse_special(R, s, t)
            special = True
    if a != api.number(0):
        if _num_parts(a)[0] < 0:
            raise UnsupportedDomainError("inverse_laplace_transform: exp(+a s) with a > 0 is not a causal transform")
        val = api.substitute(val, {t: t - a}) * heaviside_theta(t - a)
        dpart = api.substitute(dpart, {t: t - a})
    out = c * api.exp(d) * (dpart + val)
    return _simp(out) if special else out


def _atan_form(R: Expr, s: Expr):
    """w with R = pi/2 - atan(s/w) (= atan(w/s) for s > 0), or None."""
    if R.kind != "add":
        return None
    for f in R.args:
        g = f.args[1] if f.kind == "mul" and len(f.args) == 2 and f.args[0] == api.number(-1) else f
        if _is_call(g, "atan"):
            arg = g.args[0]
            w_ = _simp(s / arg)
            if not _has(w_, s) and _is_zero(R - (api.pi / 2 - api.atan(s / w_))):
                return w_
    return None


# ------------------------------------------------------------------------------------------------ inverse Laplace: table of non-rational pairs

def _frac(e: Expr):
    """The exact rational value of a number expression, or None."""
    from fractions import Fraction
    if isinstance(e, Expr) and e.kind == "number" and _re.fullmatch(r"-?\d+(/\d+)?", str(e)):
        return Fraction(str(e))
    return None


def _s_power(f: Expr, s: Expr):
    """p (a Fraction) with f = s^p, or None."""
    if f == s:
        from fractions import Fraction
        return Fraction(1)
    if f.kind == "pow" and f.args[0] == s:
        return _frac(f.args[1])
    return None


def _inv_sqrt_family(a: Expr, p, t: Expr):
    """Inverse Laplace transform of s^p exp(-a sqrt(s)) (2 p an integer, a > 0): the derivatives in a of
    a exp(-a^2 / (4 t)) / (2 sqrt(pi) t^(3/2)) for p >= 0 and the erfc integrals for p = -1/2 ... -2 (Erdelyi 1954, 5.3)."""
    k = int(2 * p)
    if k != 2 * p:
        return None
    ex = api.exp(-a ** 2 / (4 * t))
    erfc = api.erfc(a / (2 * api.sqrt(t)))
    if k >= 0:
        av = api.symbol("wsA")
        g = av                                   # f = g exp(-a^2 / (4 t)) / (2 sqrt(pi) t^(3/2)); -d/da of it:
        for _ in range(k):
            g = api.expand(-(api.diff(g, av) - av * g / (2 * t)))
        g = api.together(api.substitute(g, {av: a}))
        return g * ex / (2 * api.sqrt(api.pi) * t ** api.rational(3, 2))
    return {-1: ex / api.sqrt(api.pi * t), -2: erfc,
            -3: 2 * api.sqrt(t) * ex / api.sqrt(api.pi) - a * erfc,
            -4: (t + a ** 2 / 2) * erfc - a * api.sqrt(t) * ex / api.sqrt(api.pi)}.get(k)


def _inv_exp_inv_family(c: Expr, p, t: Expr):
    """s^p exp(c / s) for p = -1/2, -3/2 (cos/cosh, sin/sinh of 2 sqrt(|c| t)) and p = -(n + 1) (Bessel J_n, I_n)."""
    neg = _num_parts(c)[0] < 0
    a = -c if neg else c
    r = 2 * api.sqrt(a * t)
    from fractions import Fraction
    pf = p
    if pf.denominator == 1 and pf <= -1:
        n = int(-pf) - 1
        pref = (t / a) ** api.rational(n, 2) if n else api.number(1)
        return pref * (api.besselJ(n, r) if neg else api.besselI(n, r))
    if pf == Fraction(-1, 2):
        return (api.cos(r) if neg else api.cosh(r)) / api.sqrt(api.pi * t)
    if pf == Fraction(-3, 2):
        return (api.sin(r) if neg else api.sinh(r)) / api.sqrt(api.pi * a)
    return None


def _bessel_power(b: Expr, e: Expr, pw, s: Expr, t: Expr):
    """s^pw (s^2 + w2)^e with e = -(m + 1/2): t^m J_m(w t) sqrt(pi) / (2^m Gamma(m + 1/2) w^m) (I_m for w2 < 0);
    for pw = 1 its derivative (Erdelyi 1954, 4.14)."""
    ln = _poly_coeffs(b, s) if _is_rational(b, s) else None
    ef = _frac(e)
    if ln is not None and set(ln) == {0, 2} and ef is not None and ef < 0 and ef.denominator > 2 and pw == 0:
        rho, w2 = -e, ln[0] / ln[2]                   # sqrt(pi)/Gamma(rho) (t/(2 w))^(rho - 1/2) J_(rho - 1/2)(w t)
        pos = _num_parts(w2)[0] > 0
        w = _sqrt_param(w2 if pos else -w2)
        J = api.besselJ if pos else api.besselI
        nu = rho - api.rational(1, 2)
        return ln[2] ** e * api.sqrt(api.pi) / api.gamma(rho) * (t / (2 * w)) ** nu * J(nu, w * t)
    if ln is None or set(ln) != {0, 2} or ef is None or ef.denominator != 2 or ef >= 0 or pw not in (0, 1):
        return None
    from fractions import Fraction
    m = int(-ef - Fraction(1, 2))
    c2, w2 = ln[2], ln[0] / ln[2]
    pos = _num_parts(w2)[0] > 0
    w = _sqrt_param(w2 if pos else -w2)
    J = api.besselJ if pos else api.besselI
    const = api.rational(4 ** m * math.factorial(m), 2 ** m * math.factorial(2 * m))      # sqrt(pi) / (2^m Gamma(m + 1/2))
    if pw == 0:
        out = const * t ** m * J(m, w * t) / w ** m
    elif m >= 1:
        out = const * t ** m * J(m - 1, w * t) / w ** (m - 1)
    else:                                               # s / sqrt(s^2 + w2) = delta(t) -/+ w J1(w t)
        out = dirac_delta(t) - w * J(1, w * t) if pos else dirac_delta(t) + w * J(1, w * t)
        return out / api.sqrt(c2) if c2 != api.number(1) else out
    return out * c2 ** e


def _log_args(arg: Expr, s: Expr):
    """The list [(k, kind, a)] with log(arg) = sum k log(s + a) (kind 'lin') or k log(s^2 + a) ('quad'), or None."""
    out = []
    try:
        N, D = api.numerator(api.together(arg)), api.denominator(api.together(arg))
    except Exception:  # noqa: BLE001
        return None
    for P, sg in ((N, 1), (D, -1)):
        const, items = _den_factors(P, s)
        for q, k in items:
            cs = _poly_coeffs(q, s)
            if set(cs) <= {0, 1} and 1 in cs and cs[1] == api.number(1):
                out.append((sg * k, "lin", cs.get(0, api.number(0))))
            elif set(cs) == {0, 2} and cs[2] == api.number(1):
                out.append((sg * k, "quad", cs[0]))
            elif set(cs) == {0, 1} and 1 in cs:                 # c s + d
                out.append((sg * k, "lin", cs.get(0, api.number(0)) / cs[1]))
            else:
                return None
    return out


def _inv_log(arg: Expr, s: Expr, t: Expr):
    """log of a ratio of factors s + a, s^2 + w2 (total degree 0): -sum k exp(-a t) / t, a quadratic gives
    -2 cos(w t) / t (cosh for w2 < 0)."""
    items = _log_args(arg, s)
    if items is None:
        return None
    deg = sum(k * (1 if kd == "lin" else 2) for k, kd, a in items)
    if deg != 0:
        return None
    out = api.number(0)
    for k, kd, a in items:
        if kd == "lin":
            out = out - k * api.exp(-a * t)
        elif _num_parts(a)[0] > 0:
            out = out - 2 * k * api.cos(api.sqrt(a) * t)
        else:
            out = out - 2 * k * api.cosh(api.sqrt(-a) * t)
    return out / t


def _inverse_table(R: Expr, s: Expr, t: Expr):
    """Non-rational inverse Laplace pairs (Erdelyi, Tables of Integral Transforms I, ch. 5; Abramowitz-Stegun 29.3): returns
    the original function or None."""
    from fractions import Fraction
    zero = api.number(0)
    if _is_call(R, "log") and len(R.args) == 1:
        return _inv_log(R.args[0], s, t)
    if _is_call(R, "besselK") and R.args[0] == zero:          # K_0(a s): theta(t - a) / sqrt(t^2 - a^2)
        ln = _lin(R.args[1], s)
        if ln is not None and ln[1] == zero and _num_parts(ln[0])[0] > 0:
            return heaviside_theta(t - ln[0]) / api.sqrt(t ** 2 - ln[0] ** 2)
    exps, pw, rest, c = [], Fraction(0), [], api.number(1)
    for f in _factors(R):
        p = _s_power(f, s)
        if p is not None:
            pw += p
        elif _is_call(f, "exp") and len(f.args) == 1:
            exps.append(f)
        else:
            rest.append(f)
    # log(s)^2 / s: (log t + gamma)^2 - pi^2/6
    if len(rest) == 1 and not exps and pw == -1 and rest[0].kind == "pow" and _is_call(rest[0].args[0], "log") \
            and rest[0].args[0].args[0] == s and _int(rest[0].args[1]) == 2:
        return (api.log(t) + api.EulerGamma) ** 2 - api.pi ** 2 / 6
    # asinh(s / w) / sqrt(s^2 + w^2): -(pi/2) Y_0(w t) (Erdelyi 4.14 (6))
    ash = [f for f in rest if _is_call(f, "asinh")]
    if len(ash) == 1 and len(rest) == 2 and not exps and pw == 0:
        other = rest[1 - rest.index(ash[0])]
        ln = _lin(ash[0].args[0], s)
        if ln is not None and ln[1] == zero and other.kind == "pow" and _frac(other.args[1]) == Fraction(-1, 2):
            w = 1 / ln[0]
            if _is_zero(other.args[0] - (s ** 2 + w ** 2)):
                return -api.pi * api.besselY(0, w * t) / 2
    # log(s) / s^(n + 1): t^n (psi(n + 1) - log t) / n!
    if len(rest) == 1 and not exps and _is_call(rest[0], "log") and rest[0].args[0] == s and pw.denominator == 1 and pw <= -1:
        n = int(-pw) - 1
        harm = sum((api.rational(1, j) for j in range(1, n + 1)), zero)
        return t ** n * (harm - api.EulerGamma - api.log(t)) / math.factorial(n)
    if len(exps) == 1 and not rest:
        cc, dep = _split(exps[0].args[0], s)
        if len(dep) == 1:
            q = _s_power(dep[0], s)
            if q == Fraction(1, 2) and _num_parts(-cc)[0] > 0:          # exp(-a sqrt(s))
                return _inv_sqrt_family(-cc, pw, t)
            if q == Fraction(-1) and pw < 0:
                return _inv_exp_inv_family(cc, pw, t)
        # exp(s^2 / (4 w^2)) erfc(s / (2 w)) (/ s): exp(-w^2 t^2) and erf(w t)
    # 1 / (s sqrt(s + a)): erf(sqrt(a t)) / sqrt(a)
    if len(rest) == 1 and not exps and pw == -1 and rest[0].kind == "pow" and _frac(rest[0].args[1]) == Fraction(-1, 2):
        ln = _lin(rest[0].args[0], s)
        if ln is not None and ln[0] == api.number(1):
            return api.erf(api.sqrt(ln[1] * t)) / api.sqrt(ln[1])
    # a single (s + a)^(-1/2): exp(-a t) / sqrt(pi t) (shift of s^(-1/2))
    if len(rest) == 1 and not exps and pw == 0 and rest[0].kind == "pow" and _frac(rest[0].args[1]) is not None and _frac(rest[0].args[1]).denominator == 2:
        ln = _lin(rest[0].args[0], s)
        if ln is not None and ln[0] == api.number(1) and ln[1] != zero:
            ex = rest[0].args[1]
            return api.exp(-ln[1] * t) * t ** (-ex - 1) / api.gamma(-ex)
    # Bessel: (s^2 + w2)^(-(m + 1/2)), s (s^2 + w2)^(-(m + 1/2))
    if len(rest) == 1 and not exps and rest[0].kind == "pow" and pw in (0, 1):
        r = _bessel_power(rest[0].args[0], rest[0].args[1], int(pw), s, t)
        if r is not None:
            return r
    # exp(s^2 / (4 w^2)) erfc(s / (2 w)) / s^j, j = 0, 1
    ec = [f for f in rest if _is_call(f, "erfc")]
    if len(ec) == 1 and len(exps) == 1 and len(rest) == 1 and pw in (0, -1):
        ln = _lin(ec[0].args[0], s)
        if ln is not None and ln[1] == zero:
            w = 1 / (2 * ln[0])
            if _is_zero(exps[0].args[0] - s ** 2 / (4 * w ** 2)):
                return api.erf(w * t) if pw == -1 else 2 * w * api.exp(-w ** 2 * t ** 2) / api.sqrt(api.pi)
    return None


def _inverse_special(R: Expr, s: Expr, t: Expr) -> Expr:
    zero = api.number(0)
    tab = _inverse_table(R, s, t)
    if tab is not None:
        return tab
    base, ex = _mono(R, s)
    # s^(-a), non-integer
    if base == s and not _has(ex, s) and _int(ex) is None:
        return t ** (-ex - 1) / api.gamma(-ex)
    if R.kind == "pow" and _int(R.args[1]) is None:
        b, e = R.args
        ln = _poly_coeffs(b, s) if _is_rational(b, s) else None
        if ln is not None and e == api.rational(-1, 2) and set(ln) == {0, 2}:
            w2 = ln[0] / ln[2]
            if ln[2] != api.number(1):
                return _inverse_special(1 / api.sqrt(b / ln[2]), s, t) / api.sqrt(ln[2])
            w = api.sqrt(w2)
            return api.besselJ(0, w * t) if _num_parts(w2)[0] > 0 else api.besselI(0, api.sqrt(-w2) * t)
    if _is_call(R, "atan") and len(R.args) == 1:
        arg = R.args[0]
        if arg.kind == "mul" or arg.kind == "pow":
            w = _simp(arg * s)
            if not _has(w, s):
                return api.sin(w * t) / t
    raise UnsupportedDomainError(f"inverse_laplace_transform: no rule for {R}")


def _inverse_closed(R: Expr, s: Expr, t: Expr):
    """The W7-3 methods in order: rational in sqrt(s + a), one series at s = oo, one shift of s."""
    for method in (_inverse_sqrt_rational, _inverse_series, _inverse_shifted):
        r = method(R, s, t)
        if r is not None:
            return r
    return None


def _gamma_value(q: Expr) -> Expr:
    """Gamma(q) exactly for an integer or half-integer q > 0 (sqrt(pi) (2n)!/(4^n n!) at n + 1/2)."""
    v = _frac(q)
    if v is not None and v > 0 and v.denominator in (1, 2):
        if v.denominator == 1:
            return api.number(math.factorial(int(v) - 1))
        n = int(v - v.__class__(1, 2))
        return api.sqrt(api.pi) * api.rational(math.factorial(2 * n), 4 ** n * math.factorial(n))
    return api.gamma(q)


def _tidy_erf(e: Expr) -> Expr:
    """Expanded sum with erfc(-u) = 2 - erfc(u) and c R - c R erf(u) = c R erfc(u) (Mathematica's form)."""
    from .calculus import power_expand
    e = api.expand(power_expand(e))
    terms = _terms(e, expand=False)
    keyed = {}
    order = []
    for g in terms:
        c, rest, erfarg = _one(), [], None
        for f in _factors(g):
            if f.kind == "number":
                c = c * f
            elif _is_call(f, "erf") and erfarg is None:
                erfarg = f.args[0]
                lead = erfarg.args[0] if erfarg.kind == "mul" else erfarg
                if lead.kind == "number" and _num_parts(lead)[0] < 0:      # erf is odd
                    erfarg, c = -erfarg, -c
            else:
                rest.append(f)
        key = (str(_prod(rest)), None if erfarg is None else str(erfarg))
        if key not in keyed:
            order.append(key)
            keyed[key] = [api.number(0), _prod(rest), erfarg]
        keyed[key][0] = keyed[key][0] + c
    out = api.number(0)
    used = set()
    for key in order:
        if key in used:
            continue
        c, rest, arg = keyed[key]
        if arg is not None:
            k0 = (key[0], None)
            if k0 in keyed and k0 not in used and api.together(keyed[k0][0] + c) == api.number(0):
                used.add(k0)
                out = out + keyed[k0][0] * rest * api.erfc(arg)
                continue
            out = out + c * rest * api.erf(arg)
        else:
            out = out + c * rest
        used.add(key)
    return out


def _inverse_series(R: Expr, s: Expr, t: Expr):
    """c s^(-rho) pFq(A; B; lam / s^M) term by term (the single-series Meijer-G class): c t^(rho - 1) / Gamma(rho)
    pF(q+M)(A; B, rho/M, ..., (rho + M - 1)/M; lam t^M / M^M), entire in t. The factor is exp(c / s^M) (0F0) or
    (s^M + c)^e = s^(M e) (1 + c / s^M)^e (1F0). Closed by the hypergeometric special cases (Bessel, erf, exp)."""
    c, dep = _split(R, s)
    rho, ser = api.number(0), None
    for f in dep:
        if f == s or (f.kind == "pow" and f.args[0] == s and not _has(f.args[1], s)):
            rho = rho - (f.args[1] if f.kind == "pow" else _one())
            continue
        if ser is not None:
            return None
        if _is_call(f, "exp"):
            pa = _power_arg(f.args[0], s)
            M = _frac(pa[1]) if pa is not None else None
            if M is None or M.denominator != 1 or M >= 0:
                return None
            ser = ([], [], pa[0], int(-M))
            continue
        b, e = _mono(f, s)
        if b.kind != "add" or not _is_rational(b, s) or _has(e, s):
            return None
        cs = _poly_coeffs(b, s)
        if len(cs) != 2 or 0 not in cs:
            return None
        M = max(cs)
        lead, c0 = cs[M], cs[0]
        c = c * lead ** e
        rho = rho - M * e
        ser = ([-e], [], -c0 / lead, M)
    if ser is None:
        return None
    A, B, lam, M = ser
    rho = api.together(rho)
    rv = _frac(rho)
    if rv is not None and rv <= 0:
        return None                                   # delta terms at t = 0
    lower = list(B) + [api.together((rho + j) / M) for j in range(M)]
    z = lam * t ** M / api.number(M) ** M
    from .calculus import power_expand
    out = power_expand(_pfq_closed(list(A), lower, z, c * t ** (rho - 1) / _gamma_value(rho), t, M))
    if "expIntegralE" in str(out) or (_has_imag(out) and not _has_imag(R)):
        return None                                   # an incomplete-gamma form off the real line: not a useful answer
    return out


def _has_imag(e: Expr) -> bool:
    return _re.search(r"(?<![A-Za-z0-9_])I(?![A-Za-z0-9_])", str(e)) is not None


def _fit_ratio(rs, k, max_deg=3):
    """A rational function P(k)/Q(k) (Q monic, degrees <= max_deg) with P(j) = rs[j] Q(j) for every j, or None."""
    from .algebra import solve_linear
    zero = api.number(0)
    for d in range(max_deg + 1):
        need = 2 * d + 1
        if len(rs) < need + 2:
            return None
        ps = [api.symbol(f"wsP{i}") for i in range(d + 1)]
        qs = [api.symbol(f"wsQ{i}") for i in range(d)]
        P = sum((p * k ** i for i, p in enumerate(ps)), zero)
        Q = sum((q * k ** i for i, q in enumerate(qs)), zero) + k ** d
        eqs = [api.expand(api.substitute(P - r * Q, {k: api.number(j)})) for j, r in enumerate(rs[:need])]
        try:
            sol = solve_linear(eqs, ps + qs)
        except Exception:  # noqa: BLE001
            continue
        sol = dict(sol) if not isinstance(sol, dict) else sol
        if any(v not in sol for v in ps + qs):
            continue
        P1, Q1 = api.substitute(P, sol), api.substitute(Q, sol)
        if all(api.together(api.substitute(P1 - r * Q1, {k: api.number(j)})) == zero for j, r in enumerate(rs)):
            if all(api.together(api.substitute(Q1, {k: api.number(j)})) != zero for j in range(len(rs))):
                return P1, Q1
    return None


def _inverse_by_series(F: Expr, s: Expr, t: Expr):
    """The expansion of F at s = oo, sum_g s^(-rho_g) sum_k c_k s^(-h_g k), with each class's coefficient ratio a
    rational function of k (fitted on 16 terms, a hypergeometric series pFq(A; B; lam / s^h) with p <= q + 1, so
    F is analytic at infinity in 1/s^h), checked numerically against F at three points (certified, 25 digits);
    then the term-wise inversion of _inverse_series. Covers sums of erf/erfi/exp(c/s) kernels that no single
    table pair matches."""
    from math import gcd
    from fractions import Fraction
    from .calculus import power_expand
    from .hypergeom.recognize import _linear_factors
    u, k = api.symbol("wsU"), api.symbol("wsK")
    try:
        ser = api.series(power_expand(api.substitute(F, {s: 1 / u})), u, api.number(0), 16)
        terms = ser.terms()
    except Exception:  # noqa: BLE001
        return None
    groups = {}
    for e, c in terms:
        groups.setdefault(e - (e.numerator // e.denominator), []).append((e, c))
    out, checks = api.number(0), []
    for cls, items in groups.items():
        items.sort(key=lambda p: p[0])
        rho = items[0][0]
        if rho <= 0:
            return None
        diffs = [int(e - rho) for e, _ in items[1:]]
        h = 0
        for d_ in diffs:
            h = gcd(h, d_)
        if h == 0 or len(items) < 7:
            return None
        cs = {int((e - rho) / h): c for e, c in items}
        nmax = max(cs)
        if any(j not in cs for j in range(nmax + 1)):
            return None
        rs = [api.together(cs[j + 1] / cs[j]) for j in range(nmax)]
        fit = _fit_ratio(rs, k)
        if fit is None:
            return None
        P, Q = fit
        try:
            lp, A = _linear_factors(api.expand(P), k)
            lq, B = _linear_factors(api.expand(Q), k)
        except Exception:  # noqa: BLE001
            return None
        A, B = _cancel_params(list(A) + [api.number(1)], list(B))     # ratio lam prod(k + a) / ((k + 1) prod(k + b))
        if len(A) > len(B) + 1:
            return None                               # divergent at infinity: not analytic there
        lam = api.together(lp / lq)
        rq = api.rational(rho.numerator, rho.denominator)
        c0 = cs[0]
        checks.append((c0, rq, A, B, lam, h))
        lower = list(B) + [api.together((rq + j) / h) for j in range(h)]
        z = lam * t ** h / api.number(h) ** h
        out = out + power_expand(_pfq_closed(list(A), lower, z, c0 * t ** (rq - 1) / _gamma_value(rq), t, h))
    if not checks or _has_hyper(out) and not _has_hyper(F) or (_has_imag(out) and not _has_imag(F)):
        return None
    for s0 in (api.rational(7, 2), api.number(5), api.rational(29, 3)):
        try:
            lhs = api.substitute(F, {s: s0})
            rhs = sum((c0 * s0 ** (-rq) * api.hypergeometricPFQ(list(A), list(B), lam / s0 ** h)
                       for c0, rq, A, B, lam, h in checks), api.number(0))
            if abs(complex(api.evaluate(_sample(lhs - rhs), backend="arb", digits=25))) > 1e-18:
                return None
        except Exception:  # noqa: BLE001
            return None
    return out


def _sqrt_radicand(R: Expr, s: Expr):
    """a with every s-dependent radical of R a power (s + a)^(n/2), or None."""
    found = set()
    for node in _calls_and_pows(R):
        if node.kind == "pow" and _has(node.args[0], s):
            v = _frac(node.args[1])
            if v is None:
                return None
            if v.denominator == 2:
                ln = _lin(node.args[0], s)
                if ln is None or ln[0] != _one():
                    return None
                found.add(ln[1])
            elif v.denominator != 1:
                return None
    return found.pop() if len(found) == 1 else None


def _calls_and_pows(e: Expr):
    out, stack, seen = [], [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        out.append(n)
        stack.extend(n.args)
    return out


def _inverse_sqrt_rational(R: Expr, s: Expr, t: Expr):
    """R rational in u = sqrt(s + a), times exp(-k u) (k > 0) at most: partial fractions in u, then per term
    1/(u - r)^n by derivatives in r of exp(r^2 t) (1/sqrt(pi t) e^... + r erfc(...)) (Abramowitz-Stegun 29.3.37,
    29.3.88), u^(-j) by the exp(-k sqrt(s)) family, all times exp(-a t)."""
    from .calculus import power_expand
    a = _sqrt_radicand(R, s)
    if a is None:
        return None
    u = api.symbol("wsU")
    G = power_expand(api.substitute(R, {s: u ** 2 - a}))
    k = api.number(0)
    rest = []
    for f in _factors(G):
        if _is_call(f, "exp"):
            ln = _lin(f.args[0], u)
            if ln is None or ln[1] != api.number(0) or _num_parts(-ln[0])[0] <= 0:
                return None
            k = k - ln[0]
        else:
            rest.append(f)
    G = _prod(rest)
    if not _is_rational(G, u):
        return None
    try:
        parts = _terms(api.apart(api.together(G), u), expand=False)
    except Exception:  # noqa: BLE001
        return None
    rv = api.symbol("wsR")
    out = api.number(0)
    for term in parts:
        c, dep = _split(term, u)
        if not dep:
            if k != api.number(0):
                v = _inv_sqrt_family(k, 0, t)
            else:
                return None                           # a constant: delta(t), not in this method
            out = out + c * v
            continue
        if len(dep) != 1 or (dep[0].kind == "pow" and dep[0].args[0].kind == "add" and
                             set(_poly_coeffs(dep[0].args[0], u)) == {0, 2} and _int(dep[0].args[1]) == -1):
            q = _sqrt_quadratic(term, u, t, k)            # (alpha u + beta) / (u^2 + c)
            if q is None:
                return None
            out = out + q
            continue
        b, e = _mono(dep[0], u)
        n = _int(e)
        if n is None:
            return None
        if b == u:
            if k != api.number(0):
                v = _inv_sqrt_family(k, _frac(api.rational(n, 2)), t)
            elif n < 0 or n % 2:                      # u^n = (s + a)^(n/2)
                v = t ** api.rational(-n - 2, 2) / (_gamma_value(api.rational(-n, 2)) if n < 0 else api.gamma(api.rational(-n, 2)))
            else:
                return None
            if v is None:
                return None
            out = out + c * v
            continue
        ln = _lin(b, u)
        if ln is None or n >= 0:
            return None
        c = c / ln[0] ** (-n)
        r = -ln[1] / ln[0]
        if k == api.number(0):                        # erfc(-r sqrt(t)) = 1 + erf(r sqrt(t)); erfc restored by _tidy_erf
            base = 1 / (api.sqrt(api.pi) * api.sqrt(t)) + rv * api.exp(rv ** 2 * t) * (1 + api.erf(rv * api.sqrt(t)))
        else:
            base = (api.exp(-k ** 2 / (4 * t)) / api.sqrt(api.pi * t)
                    + rv * api.exp(-rv * k + rv ** 2 * t) * api.erfc(k / (2 * api.sqrt(t)) - rv * api.sqrt(t)))
        m = -n
        if m > 1:
            base = api.diff(base, rv, m - 1) / math.factorial(m - 1)
        out = out + c * api.substitute(base, {rv: r})
    return _tidy_erf(api.exp(-a * t) * out if a != api.number(0) else out)


def _sqrt_quadratic(term: Expr, u: Expr, t: Expr, k: Expr):
    """(alpha u + beta) / (u^2 + c), u = sqrt(s): alpha (1/sqrt(pi t) - w exp(-w^2 t) erfi(w sqrt(t))) + beta
    exp(-c t) for c = w^2 > 0 (erf and exp(w^2 t) for c = -w^2); the pair of conjugate poles of A-S 29.3.37."""
    if k != api.number(0):
        return None
    tg = api.together(term)
    N, D = api.numerator(tg), api.denominator(tg)
    dc, nc = _poly_coeffs(api.expand(D), u), _poly_coeffs(api.expand(N), u)
    if set(dc) != {0, 2} or not set(nc) <= {0, 1}:
        return None
    c = dc[0] / dc[2]
    alpha, beta = nc.get(1, api.number(0)) / dc[2], nc.get(0, api.number(0)) / dc[2]
    pos = _num_parts(c)[0] > 0
    w = _sqrt_param(c if pos else -c)
    st = api.sqrt(t)
    if pos:
        odd = 1 / api.sqrt(api.pi * t) - w * api.exp(-w ** 2 * t) * api.erfi(w * st)
    else:
        odd = 1 / api.sqrt(api.pi * t) + w * api.exp(w ** 2 * t) * api.erf(w * st)
    return alpha * odd + beta * api.exp(-c * t)


def _inverse_shifted(R: Expr, s: Expr, t: Expr):
    """exp(-b t) L^-1[R(s - b)] for the shift b that makes a factor s + b or s^2 + 2 b s + c pure (one level)."""
    cands = []
    for f in _factors(R):
        b, _ = _mono(f, s)
        if b.kind == "mul" and _is_rational(b, s):
            b = api.expand(b)
        if b.kind == "add" and _is_rational(b, s):
            cs = _poly_coeffs(b, s)
            deg = max(cs)
            if deg in (1, 2) and cs.get(deg - 1, api.number(0)) != api.number(0):
                cands.append(cs[deg - 1] / (deg * cs[deg]))
    for b in cands:
        R2 = api.substitute(R, {s: s - b})
        R2 = _prod(api.expand(f) if f.kind == "add" else
                   (api.expand(f.args[0]) ** f.args[1] if f.kind == "pow" and f.args[0].kind == "add" else f)
                   for f in _factors(R2))
        for method in (_inverse_table, _inverse_sqrt_rational, _inverse_series):
            try:
                r = method(R2, s, t)
            except UnsupportedDomainError:
                r = None
            if r is not None:
                return api.exp(-b * t) * r
    return None


def inverse_laplace_transform(F, s, t):
    """The inverse Laplace transform (Mathematica's InverseLaplaceTransform).

    Rational functions of s through the residues at the poles (``rootSum`` for irreducible factors of degree
    >= 3), polynomial parts as derivatives of ``dirac_delta``, exp(-a s) R(s) as ``heaviside_theta(t - a)`` times
    the shifted inverse, and the table pairs t^a, Bessel, arctan."""
    F, s, t = _e(F), _e(s), _e(t)
    out = api.number(0)
    m = _atan_form(api.expand(F), s)
    if m is not None:
        return api.sin(m * t) / t
    bn = _bessel_n_form(F, s, t)
    if bn is not None:
        return bn
    try:
        for g in _terms(F):
            out = out + _inverse_term(g, s, t)
    except UnsupportedDomainError:
        r = _inverse_by_series(F, s, t)             # the whole sum as one series at s = oo (terms may cancel)
        if r is None:
            raise
        return _simp(r)
    return out


# ------------------------------------------------------------------------------------------------ Fourier

def _fourier_prefactor(a, b, sign):
    a, b = _e(a), _e(b)
    return api.sqrt(api.modulus(b) / (2 * api.pi) ** (1 - sign * a))


def _canon_delta(e: Expr) -> Expr:
    """diracDelta(-u) -> diracDelta(u) (even order) for a negative leading coefficient."""
    def fn(node):
        if _is_call(node, "diracDelta") and len(node.args) == 1 and (_orders_of(node) or [0])[0] % 2 == 0:
            a = node.args[0]
            fs = list(_core.free_symbols(a))
            ln = _lin(a, fs[0]) if len(fs) == 1 else None
            if ln is not None and ln[0].kind == "number" and _num_parts(ln[0])[0] < 0:
                return api.rebuild(node, [api.expand(-a)])
        return None
    return _map(e, fn)


def _delta_arg_fix(e: Expr, k: Expr, b: Expr) -> Expr:
    """diracDelta(b k) -> diracDelta(k)/|b| (derivatives: / (|b| b^n))."""
    if b == _one():
        return e

    def fn(node):
        if _is_call(node, "diracDelta") and len(node.args) == 1:
            ln = _lin(node.args[0], k)
            if ln is not None and ln[1] == api.number(0) and ln[0] != _one():
                n = (_orders_of(node) or [0])[0]
                d = dirac_delta(k) if not n else api.diff(dirac_delta(k), k, n)
                return d / (api.modulus(ln[0]) * ln[0] ** n)
        return None
    return _map(e, fn)


class _Four:
    """I(w) = int f(x) exp(i w x) dx over the real line."""

    def __init__(self, x: Expr, w: Expr):
        self.x, self.w = x, w
        self.extra = []

    def ft(self, f: Expr) -> Expr:
        out = api.number(0)
        for g in _terms(f):
            out = out + self.term(g)
        return out

    def dw(self, e: Expr, n: int) -> Expr:
        """(-i d/dw)^n e."""
        return (-api.I) ** n * api.diff(e, self.w, n)

    def term(self, g: Expr) -> Expr:
        x, w = self.x, self.w
        c, dep = _split(g, x)
        if not dep:
            return c * 2 * api.pi * dirac_delta(w)
        R = _prod(dep)
        base, ex = _mono(R, x)
        n = _int(ex)
        if base == x and n is not None and n < 0:     # principal value / Hadamard part: i pi (i w)^(n-1) sign(w) / (n-1)!
            m = -n
            return c * api.I * api.pi * (api.I * w) ** (m - 1) * api.sign(w) / math.factorial(m - 1)
        if _is_rational(R, x) and not any(_is_call(f, "exp") for f in dep):
            return c * self.rational(R)
        return c * self.core(dep)

    def rational(self, R: Expr) -> Expr:
        x, w = self.x, self.w
        lam = api.I * w
        deltas = []

        def polydelta(cs, D):
            for j, cj in cs.items():
                deltas.append(cj / D * 2 * api.pi * (-api.I) ** j * (dirac_delta(w) if j == 0 else api.diff(dirac_delta(w), w, j)))
            return api.number(0)
        Rt = api.together(R)
        try:
            up = _residue_sum(Rt, x, lam, "upper", polydelta)
            deltas.clear()
            lo = _residue_sum(Rt, x, lam, "lower", polydelta)
        except _NoRule:
            up = lo = api.number(0)
            polydelta(_poly_coeffs(api.numerator(Rt), x), api.denominator(Rt))
        dsum = sum(deltas, api.number(0))
        if up == api.number(0) and lo == api.number(0):
            return dsum
        return self.join(2 * api.pi * api.I * up, -2 * api.pi * api.I * lo, self._parity(Rt)) + dsum

    def _parity(self, R: Expr):
        """+1 / -1 when the rational function R is even / odd in x (then the transform is even / odd in w, no
        simplifier call needed to compare the two half planes), else 0."""
        x = self.x
        Rm = api.substitute(R, {x: -x})
        for sg in (1, -1):
            d = api.numerator(api.together(Rm - sg * R))
            if d == api.number(0) or api.expand(d) == api.number(0):
                return sg
        return 0

    def join(self, Vp: Expr, Vm: Expr, parity: int = 0) -> Expr:
        w = self.w
        zero = api.number(0)
        if parity and Vp != zero and Vm != zero:
            f = _simp(api.substitute(Vp, {w: api.modulus(w)}))
            return f if parity > 0 else api.sign(w) * f
        if _is_zero(Vm):
            return _simp(Vp) * heaviside_theta(w)
        if _is_zero(Vp):
            return _simp(Vm) * heaviside_theta(-w)
        flip = api.substitute(Vp, {w: -w})
        if _is_zero(Vm - flip):
            return _simp(api.substitute(Vp, {w: api.modulus(w)}))
        if _is_zero(Vm + flip):
            return _simp(api.sign(w) * api.substitute(Vp, {w: api.modulus(w)}))
        ab = self._exp_pair(Vp, Vm)
        if ab is not None:                            # c exp(p w), c exp(m w): c exp(alpha w - beta |w|), as Mathematica
            return ab
        return api.piecewise([(_simp(Vp), api.gt(w, api.number(0)))], _simp(Vm))

    def _exp_pair(self, Vp: Expr, Vm: Expr):
        w = self.w
        parts = []
        for V in (Vp, Vm):
            c, dep = _split(api.expand(V), w)
            if len(dep) != 1 or not _is_call(dep[0], "exp"):
                return None
            ln = _lin(dep[0].args[0], w)
            if ln is None:
                return None
            parts.append((c * api.exp(ln[1]), ln[0]))
        (cp, p), (cm, m) = parts
        if not _is_zero(cp - cm):
            return None
        alpha, beta = api.together((p + m) / 2), api.together((m - p) / 2)
        return _simp(cp) * api.exp(alpha * w - beta * api.modulus(w))

    def core(self, fs) -> Expr:
        x, w = self.x, self.w
        zero = api.number(0)
        fs = [api.exp(f.args[1] * api.log(f.args[0])) if f.kind == "pow" and not _has(f.args[0], x) and _has(f.args[1], x) else f
              for f in fs]
        split = []                                    # exp(i c x - |x|) = exp(i c x) exp(-|x|)
        for f in fs:
            if _is_call(f, "exp") and f.args[0].kind == "add" and _lin(f.args[0], x) is None:
                lin_part = [a for a in f.args[0].args if _lin(a, x) is not None or not _has(a, x)]
                if lin_part and len(lin_part) < len(f.args[0].args):
                    rest = [a for a in f.args[0].args if a not in lin_part]
                    split += [api.exp(sum(lin_part, zero)), api.exp(sum(rest, zero))]
                    continue
            split.append(f)
        fs = split
        # shifted distributions: theta(x - a), delta(x - a), sign(x - a), abs(x - a)
        for i, f in enumerate(fs):
            if _is_call(f, *_THETA, "diracDelta", "sign", "abs"):
                ln = _lin(f.args[0], x)
                if ln is not None and ln[1] != zero and f.name != "abs" or (ln is not None and f.name == "abs" and ln[1] != zero):
                    a = -ln[1] / ln[0]
                    shifted = api.expand(api.substitute(_prod(fs), {x: x + a}))
                    return api.exp(api.I * w * a) * self.ft(shifted)
        for i, f in enumerate(fs):
            if _is_call(f, "diracDelta"):
                ln = _lin(f.args[0], x)
                if ln is None:
                    break
                n = (_orders_of(f) or [0])[0]
                h = _prod(fs[:i] + fs[i + 1:]) * api.exp(api.I * w * x)
                if n:
                    h = (-1) ** n * api.diff(h, x, n)
                return api.substitute(h, {x: zero}) / api.modulus(ln[0]) / ln[0] ** n
        # modulation exp(i c x + d)
        for i, f in enumerate(fs):
            if _is_call(f, "exp"):
                ln = _lin(f.args[0], x)
                if ln is not None:
                    c = _imag_coeff(ln[0])
                    if c is not None:
                        rest = fs[:i] + fs[i + 1:]
                        F = self.ft(_prod(rest)) if rest else 2 * api.pi * dirac_delta(w)
                        return api.exp(ln[1]) * api.substitute(F, {w: w + c})
        # theta(x) exp(lambda x) and theta(x) alone
        for i, f in enumerate(fs):
            if _is_call(f, *_THETA) and f.args[0] == x:
                rest = fs[:i] + fs[i + 1:]
                if not rest:
                    return api.pi * dirac_delta(w) + api.I / w
                for j, h in enumerate(rest):
                    if _is_call(h, "exp") and len(rest) == 1:
                        ln = _lin(h.args[0], x)
                        if ln is not None:
                            self.extra.append(api.lt(api.re(ln[0]), zero))
                            return -api.exp(ln[1]) / (ln[0] + api.I * w)
                for j, h in enumerate(rest):
                    base, ex = _mono(h, x)
                    n = _int(ex)
                    if base == x and n is not None and n >= 1:
                        return self.dw(self.core([f] + rest[:j] + rest[j + 1:]), n)
                break
        for i, f in enumerate(fs):
            base, ex = _mono(f, x)
            n = _int(ex)
            if base == x and n is not None and n >= 1 and len(fs) > 1:
                return self.dw(self.ft(_prod(fs[:i] + fs[i + 1:])), n)
        # |x|^n exp(-a |x|) and sign(x) exp(-a |x|)
        ex_f = [f for f in fs if _is_call(f, "exp") and _lin_abs(f.args[0], x) is not None]
        if len(ex_f) == 1:
            a_ = _lin_abs(ex_f[0].args[0], x)
            others = [f for f in fs if f is not ex_f[0]]
            if len(others) == 1 and _is_call(others[0], "sign") and others[0].args[0] == x:
                self.extra.append(api.gt(api.re(a_), zero))
                return 2 * api.I * w / (a_ ** 2 + w ** 2)
            if len(others) == 1:
                base, n = _mono(others[0], x)
                n = _int(n)
                if _is_call(base, "abs") and base.args[0] == x and n is not None and n >= 1:
                    av = api.symbol("wsA")
                    d = api.diff(2 * av / (av ** 2 + w ** 2), av, n) * (-1) ** n
                    self.extra.append(api.gt(api.re(a_), zero))
                    return api.substitute(d, {av: a_})
        if len(fs) == 1:
            f = fs[0]
            if _is_call(f, "sign") and f.args[0] == x:
                return 2 * api.I / w
            if _is_call(f, "exp"):
                arg = f.args[0]
                # exp(-a |x|)
                m = _lin_abs(arg, x)
                if m is not None:
                    a = m
                    self.extra.append(api.gt(api.re(a), zero))
                    return 2 * a / (a ** 2 + w ** 2)
                try:
                    cs = api.coefficients(api.expand(arg), x)
                except Exception:  # noqa: BLE001
                    cs = None
                if cs is not None and set(cs) <= {0, 1, 2} and 2 in cs:
                    al = -cs[2]
                    be, ga = cs.get(1, zero), cs.get(0, zero)
                    self.extra.append(api.gt(api.re(al), zero))
                    # exp(ga - (w - i be)^2 / (4 al)): real form exp(-(w + 3)^2 / 4) for be = 3 i
                    return api.sqrt(api.pi) / api.sqrt(al) * api.exp(ga - (w - api.I * be) ** 2 / (4 * al))
        if any(_trig_like(f, False) for f in fs):
            from .trig import trig_to_exp
            g = api.expand(trig_to_exp(_prod(fs)))
            if g != _prod(fs):
                return self.ft(g)
        return self.fallback(_prod(fs))

    def fallback(self, g: Expr) -> Expr:
        x, w = self.x, self.w
        try:
            val = _integrate(g * api.exp(api.I * w * x), x, -api.oo, api.oo)
        except Exception as err:  # noqa: BLE001
            raise UnsupportedDomainError(f"fourier_transform: no rule and no closed-form integral for {g}") from err
        if val.kind == "call" and val.name == "piecewise" and len(val.args) == 3:
            self.extra.append(val.args[1])
            return val.args[0]
        return val


def _lin_abs(arg: Expr, x: Expr):
    """a with arg = -a abs(x), or None."""
    for f in _factors(arg):
        pass
    c, dep = _split(arg, x)
    if len(dep) == 1 and _is_call(dep[0], "abs") and dep[0].args[0] == x:
        return -c
    return None


def fourier_transform(f, x, k, parameters=(0, 1), conditions: bool = False):
    """The Fourier transform sqrt(|b|/(2 pi)^(1-a)) int f(x) exp(i b k x) dx for ``parameters=(a, b)``
    (Mathematica's FourierTransform with FourierParameters -> {a, b}; the default (0, 1) is the
    symmetric convention)."""
    f, x, k = _e(f), _e(x), _e(k)
    a, b = (_e(p) for p in parameters)
    w = api.symbol("wsW")
    st = _Four(x, w)
    I = st.ft(f)
    I = api.substitute(I, {w: b * k})
    I = _delta_arg_fix(I, k, b)
    F = _canon_delta(_simp(_fourier_prefactor(a, b, 1) * I))
    return (F, api.and_(*st.extra) if st.extra else api.true) if conditions else F


def inverse_fourier_transform(F, k, x, parameters=(0, 1), conditions: bool = False):
    """The inverse Fourier transform sqrt(|b|/(2 pi)^(1+a)) int F(k) exp(-i b k x) dk."""
    F, k, x = _e(F), _e(k), _e(x)
    a, b = (_e(p) for p in parameters)
    w = api.symbol("wsW")
    st = _Four(k, w)
    I = st.ft(F)
    I = api.substitute(I, {w: -b * x})
    I = _delta_arg_fix(I, x, -b)
    f = _canon_delta(_simp(_fourier_prefactor(a, b, -1) * I))
    return (f, api.and_(*st.extra) if st.extra else api.true) if conditions else f


# ------------------------------------------------------------------------------------------------ Mellin

class _Mel:
    """M(s) = int_0^oo x^(s-1) f(x) dx; the strip of convergence is collected in ``strip``."""

    def __init__(self, x: Expr, s: Expr):
        self.x, self.s = x, s
        self.strip = []          # conditions
        self.lo = []             # lower bounds of re(s)
        self.hi = []             # upper bounds

    def mel(self, f: Expr) -> Expr:
        out = api.number(0)
        for g in _terms(f):
            out = out + self.term(g)
        return out

    def term(self, g: Expr) -> Expr:
        x, s = self.x, self.s
        c, dep = _split(g, x)
        if not dep:
            raise UnsupportedDomainError("mellin_transform: a constant has no Mellin transform")
        # x^a factor: shift
        shift = api.number(0)
        rest = []
        for f in dep:
            base, ex = _mono(f, x)
            if base == x and not _has(ex, x):
                shift = shift + ex
            else:
                rest.append(f)
        if shift != api.number(0):
            n0 = (len(self.lo), len(self.hi))
            F = self.core(rest) if rest else None
            if F is None:
                raise UnsupportedDomainError("mellin_transform: a power has no Mellin transform")
            for j in range(n0[0], len(self.lo)):
                self.lo[j] = self.lo[j] - api.re(shift)
            for j in range(n0[1], len(self.hi)):
                self.hi[j] = self.hi[j] - api.re(shift)
            return c * api.substitute(F, {s: s + shift})
        return c * self.core(rest)

    def core(self, fs) -> Expr:
        x, s = self.x, self.s
        zero, one = api.number(0), api.number(1)
        g = _prod(fs)
        re_s = api.re(s)
        # scaling and powers: g(x) = h(c x^p)
        if len(fs) == 1:
            f = fs[0]
            if _is_call(f, "exp"):
                m = _monomial(f.args[0], x)
                if m is not None:
                    c0, p = m                      # exp(c0 x^p), c0 = -c
                    c = -c0
                    self.lo.append(zero) if _num_parts(p)[0] > 0 else self.hi.append(zero)
                    if _num_parts(p)[0] > 0:
                        pass
                    return c ** (-s / p) * api.gamma(s / p) / api.modulus(p)
            if f.kind == "pow" and _int(f.args[1]) is None or (f.kind == "pow" and _int(f.args[1]) is not None and f.args[1].kind == "number" and _int(f.args[1]) < 0):
                base, ex = f.args
                b = -ex
                m = _binomial(base, x)
                if m is not None:
                    c1, c2, p = m                  # base = c1 + c2 x^p
                    if _num_parts(p)[0] > 0:
                        self.lo.append(zero)
                        self.hi.append(b * p)
                        pref = (c1 / c2) ** (s / p) * c1 ** (-b) / p
                        nb = _int(b)
                        if nb is not None and nb >= 1:          # Gamma(z) Gamma(n - z) / Gamma(n) by the reflection formula
                            z = s / p
                            poly = _prod((j - z) for j in range(1, nb))
                            return pref * api.pi / api.sin(api.pi * z) * poly / math.factorial(nb - 1)
                        return pref * api.gamma(s / p) * api.gamma(b - s / p) / api.gamma(b)
            if _is_call(f, "log") and len(f.args) == 1:
                m = _binomial(f.args[0], x)
                if m is not None and m[0] == one and m[2] == one:
                    c = m[1]
                    self.lo.append(-one)
                    self.hi.append(zero)
                    return api.pi / (s * api.sin(api.pi * s)) * c ** (-s)
            if _is_call(f, "sin", "cos") and len(f.args) == 1:
                m = _monomial(f.args[0], x)
                if m is not None and m[1] == one:
                    c = m[0]
                    self.lo.append(-one if f.name == "sin" else zero)
                    self.hi.append(one)
                    trig = api.sin(api.pi * s / 2) if f.name == "sin" else api.cos(api.pi * s / 2)
                    return c ** (-s) * api.gamma(s) * trig
            if _is_call(f, "atan") and len(f.args) == 1:
                m = _monomial(f.args[0], x)
                if m is not None and m[1] == one:
                    self.lo.append(-one)
                    self.hi.append(zero)
                    return -api.pi / (2 * s * api.cos(api.pi * s / 2)) * m[0] ** (-s)
            if _is_call(f, "erfc") and len(f.args) == 1:
                m = _monomial(f.args[0], x)
                if m is not None and m[1] == one:
                    self.lo.append(zero)
                    return m[0] ** (-s) * api.gamma((s + 1) / 2) / (s * api.sqrt(api.pi))
            if _is_call(f, "besselJ") and len(f.args) == 2 and not _has(f.args[0], x):
                m = _monomial(f.args[1], x)
                if m is not None and m[1] == one:
                    nu = f.args[0]
                    self.lo.append(-nu)
                    self.hi.append(api.rational(3, 2))
                    return m[0] ** (-s) * 2 ** (s - 1) * api.gamma((nu + s) / 2) / api.gamma(1 + (nu - s) / 2)
            if _is_call(f, *_THETA) and len(f.args) == 1:
                ln = _lin(f.args[0], x)
                if ln is not None and ln[1] != zero:
                    a = ln[1] / (-ln[0])
                    if ln[0] == -ln[1] * 1 / a * 0 or True:
                        # theta(a - x) (c<0) : integral from 0 to a of x^(s-1) = a^s/s
                        if _num_parts(ln[0])[0] < 0:
                            self.lo.append(zero)
                            return a ** s / s
                        self.hi.append(zero)
                        return -a ** s / s
        # x^p scaling of the whole function f(c x): compare with the unit-scale form via a probe
        return self.fallback(g)

    def fallback(self, g: Expr) -> Expr:
        x, s = self.x, self.s
        try:
            val = _integrate(x ** (s - 1) * g, x, api.number(0), api.oo)
        except Exception as err:  # noqa: BLE001
            raise UnsupportedDomainError(f"mellin_transform: no rule and no closed-form integral for {g}") from err
        if val.kind == "call" and val.name == "piecewise" and len(val.args) == 3:
            self.strip.append(val.args[1])
            return val.args[0]
        return val

    def condition(self):
        s = self.s
        conds = list(self.strip)
        for lo in self.lo:
            conds.append(api.gt(api.re(s), lo))
        for hi in self.hi:
            conds.append(api.lt(api.re(s), hi))
        return api.and_(*conds) if conds else api.true


def _monomial(arg: Expr, x: Expr):
    """(c, p) with arg = c x^p (c, p free of x), or None."""
    c, dep = _split(arg, x)
    if len(dep) != 1:
        return None
    base, ex = _mono(dep[0], x)
    if base == x and not _has(ex, x):
        return c, ex
    return None


def _binomial(e: Expr, x: Expr):
    """(c1, c2, p) with e = c1 + c2 x^p, or None."""
    if e.kind != "add":
        return None
    c1 = api.number(0)
    mon = None
    for term in e.args:
        if not _has(term, x):
            c1 = c1 + term
        elif mon is None:
            mon = _monomial(term, x)
            if mon is None:
                return None
        else:
            return None
    if mon is None or c1 == api.number(0):
        return None
    return c1, mon[0], mon[1]


def mellin_transform(f, x, s, conditions: bool = False):
    """The Mellin transform int_0^oo x^(s-1) f(x) dx (Mathematica's MellinTransform); ``conditions=True``
    returns ``(M, condition)`` with the strip of convergence."""
    f, x, s = _e(f), _e(x), _e(s)
    st = _Mel(x, s)
    M = _simp(st.mel(f))
    return (M, st.condition()) if conditions else M


def inverse_mellin_transform(F, s, x):
    """The inverse Mellin transform of a product of Gamma functions (table: exp(-x), (1 + x)^-b, x^a shifts and
    scalings c^-s, sin/cos, log(1 + x), pi/sin(pi s)), by matching the transforms of ``mellin_transform``."""
    F, s, x = _e(F), _e(s), _e(x)
    try:
        return _simp(_inverse_mellin_term(F, s, x))
    except UnsupportedDomainError:
        pass
    out = api.number(0)
    for g in _terms(F):
        out = out + _inverse_mellin_term(g, s, x)
    return _simp(out)


def _inverse_mellin_term(g: Expr, s: Expr, x: Expr) -> Expr:
    c, dep = _split(g, s)
    zero, one = api.number(0), api.number(1)
    scale = one                      # c0^(-s) G(s) <-> h(c0 x)
    rest = []
    for f in dep:
        if _is_call(f, "exp") and _lin(f.args[0], s) is not None and _lin(f.args[0], s)[1] == zero:
            scale = scale * api.exp(-_lin(f.args[0], s)[0])
            continue
        if f.kind == "pow" and not _has(f.args[0], s) and _has(f.args[1], s):
            ln = _lin(f.args[1], s)
            if ln is not None and ln[1] == zero:
                scale = scale * f.args[0] ** (-ln[0])
                continue
        rest.append(f)

    def done(body, with_c=True):
        if scale != one:
            body = api.substitute(body, {x: x * scale})
        return c * body if with_c else body

    # products of Gamma functions
    ups, dens, other = [], [], []
    for f in rest:
        if _is_call(f, "Gamma") and len(f.args) == 1:
            ups.append(f.args[0])
        elif f.kind == "pow" and _is_call(f.args[0], "Gamma") and f.args[1] == -one and not _has(f.args[0], s):
            dens.append(f.args[0].args[0])
        elif f.kind == "pow" and _is_call(f.args[0], "Gamma") and f.args[1] == -one:
            other.append(f)
        else:
            other.append(f)
    lins = [_lin(u, s) for u in ups]
    if not other and not dens and all(ln is not None for ln in lins):
        if len(ups) == 1:
            cc, d = lins[0]
            if cc == one:
                return done(x ** d * api.exp(-x))
            if cc == -one:
                return done(x ** (-d) * api.exp(-1 / x))
            if d == zero:
                p = 1 / cc
                return done(api.modulus(p) * api.exp(-x ** p))
        if len(ups) == 2:
            (c1, d1), (c2, d2) = lins
            if c1 == -one and c2 == one:
                (c1, d1), (c2, d2) = (c2, d2), (c1, d1)
            if c1 == one and c2 == -one:
                gam = _simp(d1 + d2)
                return done(api.gamma(gam) * x ** d1 * (1 + x) ** (-gam))
    # fixed table pairs, compared numerically at two sample points (the transforms of the table are plain
    # mpmath functions, so a candidate costs no symbolic work); a constant ratio is recovered exactly
    full = c * _prod(rest)
    fs = sorted((v for v in _core.free_symbols(full) if v != s), key=str)
    vals = _sample_values(full, s, fs)
    if vals is not None:
        cands = _mellin_candidates(x)
        for h, ref in zip(cands, _mellin_refs()):
            rs = [v / ref(sp) for v, sp in zip(vals, _MELLIN_PTS)]
            if all(abs(r - rs[0]) <= 1e-9 * abs(rs[0]) for r in rs[1:]) and abs(rs[0]) > 1e-12:
                try:
                    r = _simp(full / _Mel(x, s).mel(h))
                except Exception:  # noqa: BLE001
                    continue
                if not _has(r, s):
                    return done(h if r == one else r * h, False)
    raise UnsupportedDomainError("inverse_mellin_transform: no table pair matches")


def _num_equal(a: Expr, b: Expr, s: Expr) -> bool:
    fs = sorted((v for v in _core.free_symbols(a - b) if v != s), key=str)
    try:
        for v in (api.rational(3, 7), api.rational(5, 11)):
            sub = {s: v}
            sub.update({p: api.number(2 + k) + api.rational(1, 3) for k, p in enumerate(fs)})
            d = api.evaluate(api.substitute(a - b, sub), backend="arb", digits=20)
            if abs(float(d.real)) > 1e-10 or abs(float(d.imag)) > 1e-10:
                return False
        return True
    except Exception:  # noqa: BLE001
        return False


_MELLIN_PTS = (3 / 7, 5 / 11)


def _sample_values(full: Expr, s: Expr, params):
    """full at s = 3/7 and 5/11 (parameters at fixed positive samples) as Python complex numbers, or None."""
    out = []
    try:
        for sp in (api.rational(3, 7), api.rational(5, 11)):
            sub = {s: sp}
            sub.update({p: api.number(2 + k) + api.rational(1, 3) for k, p in enumerate(params)})
            v = api.evaluate(api.substitute(full, sub), backend="arb", digits=17)
            out.append(complex(float(v.real), float(v.imag)))
    except Exception:  # noqa: BLE001
        return None
    return out


def _mellin_refs():
    """Mellin transforms of ``_mellin_candidates`` as numeric functions (mpmath), in the same order."""
    import mpmath as mp
    g = mp.gamma
    return [lambda z: g(z) * g(1 - z), lambda z: g(z) * g(2 - z), lambda z: g(z) * g(3 - z) / 2,
            lambda z: mp.pi / (z * mp.sin(mp.pi * z)), lambda z: g(z) * mp.sin(mp.pi * z / 2),
            lambda z: g(z) * mp.cos(mp.pi * z / 2), lambda z: -mp.pi / (2 * z * mp.cos(mp.pi * z / 2)),
            lambda z: g((z + 1) / 2) / (mp.sqrt(mp.pi) * z), lambda z: g(z / 2) / 2,
            lambda z: g(z / 2) * g(1 - z / 2) / 2, lambda z: 2 ** (z - 1) * g(z / 2) / g(1 - z / 2), lambda z: 1 / z]


def _mellin_candidates(x: Expr):
    return [1 / (1 + x), 1 / (1 + x) ** 2, 1 / (1 + x) ** 3, api.log(1 + x), api.sin(x), api.cos(x), api.atan(x), api.erfc(x), api.exp(-x ** 2),
            1 / (1 + x ** 2), api.besselJ(0, x), api.unitStep(1 - x)]


# ------------------------------------------------------------------------------------------------ script bindings

_OPTION_NAMES = {"parameters": "parameters", "fourierParameters": "parameters", "conditions": "conditions",
                 "generateConditions": "conditions"}


def _script(fn):
    """Script call: trailing ``name = value`` options (``parameters = {a, b}``, ``conditions = true``) become keywords."""
    from .calculus import Equation

    def call(*args, **kw):
        pos = []
        for a in args:
            if isinstance(a, Equation) and str(a.lhs) in _OPTION_NAMES:
                v = a.rhs
                if isinstance(v, Expr) and v.kind == "call" and v.name in ("true", "false"):
                    v = v.name == "true"
                kw[_OPTION_NAMES[str(a.lhs)]] = v
            else:
                pos.append(a)
        return fn(*pos, **kw)
    return call


SCRIPT_FUNCTIONS = {
    "laplaceTransform": _script(laplace_transform),
    "inverseLaplaceTransform": _script(inverse_laplace_transform),
    "fourierTransform": _script(fourier_transform),
    "inverseFourierTransform": _script(inverse_fourier_transform),
    "mellinTransform": _script(mellin_transform),
    "inverseMellinTransform": _script(inverse_mellin_transform),
}
