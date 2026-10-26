"""Real and continuous antiderivatives of real trigonometric integrands (gap 1 of the integration plan).

Antiderivatives found through t = tan(x/2) (Risch-Norman, the trigonometric route of algint, the half-angle
rules) are often complex on whole intervals or jump where t passes through infinity although the integrand
is continuous there:

- ``log(tan(x/2) + 1) - log(tan(x/2) - 1)`` (for sec x) has imaginary part -I pi on (-pi/2, pi/2);
- ``2/sqrt(3) atan(tan(x/2)/sqrt(3))`` (for 1/(2 + cos x)) jumps by 2 pi/sqrt(3) at x = pi.

``real_continuous(F, f, x)`` rewrites such an F:

1. **Logarithms of real functions** (Rioboo's idea for the logarithmic part, with log|u| written without abs):
   the terms c log(u) are merged over integer combinations; a merged argument B that changes sign becomes
   (c/2) log(B^2), B^2 reduced to sines and cosines of multiple angles (trig_reduce of numerator and
   denominator after clearing tan), so that (1/2) log((1 + sin x)/(1 - sin x)) appears; it is written
   atanh(sin x) (|sin x| < 1 where the integrand is finite). An argument that is negative wherever it is
   defined becomes log(-B).
2. **Arctangents that jump.** c atan(B) with B rational in t = tan(u) (u linear in x): Rioboo's LogToAtan in
   t removes the finite poles (atan of polynomials P(t)); an odd-degree P jumps at t = oo, and is written
   atan(k t) + atan((P - k t)/(1 + k t P)) with 1 + k t P > 0 for all real t, then atan(k tan u) =
   u + atan((k - 1) sin 2u/((1 + k) + (1 - k) cos 2u)) (Jeffrey and Rich, 1994), continuous on the real line;
   the remaining arctangents are rational in sin 2u, cos 2u with a denominator that does not vanish.

The result is checked: its derivative equals f (exact zero test), it is real at sample points, and it has no
jumps at the points where the old form jumped (numerically, at the jump points and between). Otherwise F is
returned unchanged.
"""

from __future__ import annotations

from fractions import Fraction

from . import _core
from ._core import Expr
from .api import (I, atan, atanh, coefficients, cos, diff, evaluate, expand, fraction, free_symbols, log, number,
                  rational, sin, substitute, symbol, tan, together)

__all__ = ["real_continuous"]

_CIRC = ("sin", "cos", "tan", "sec", "csc", "cot")
_T = symbol("wsRealT")


# ---------------------------------------------------------------------------------------------- helpers

def _nodes(e: Expr):
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        yield n
        stack.extend(n.args)


def _has_trig(e: Expr) -> bool:
    return any(n.kind == "call" and n.name in _CIRC for n in _nodes(e))


def _has_exp(e: Expr, x: Expr) -> bool:
    """e contains exp of an x-dependent argument (hyperbolic answers through exp(x))."""
    return any(n.kind == "call" and n.name == "exp" and x in free_symbols(n) for n in _nodes(e))


def _transcendental(e: Expr, x: Expr) -> bool:
    """e contains a function call or a radical depending on x (logarithms of rational functions keep the usual
    log form)."""
    return any((n.kind == "call" or (n.kind == "pow" and not _integer_exponent(n))) and x in free_symbols(n)
               for n in _nodes(e))


def _integer_exponent(n: Expr) -> bool:
    ex = n.args[1]
    if not ex.is_number():
        return False
    try:
        return Fraction(str(ex)).denominator == 1
    except ValueError:
        return False


def _depends(e: Expr, x: Expr) -> bool:
    return x in free_symbols(e)


def _num(e: Expr, x: Expr, v) -> complex | None:
    try:
        return complex(evaluate(substitute(e, {x: v}), backend="arb", digits=20))
    except Exception:  # noqa: BLE001 - a pole or an undefined value at the point
        return None


def _samples(x0: float = 0.0, period: float = 6.283185307179586, n: int = 23):
    """Rational sample points over two periods around x0 (avoiding special points)."""
    out = []
    for k in range(n):
        v = x0 - period + (2 * period) * (k + 0.37) / n
        out.append(rational(round(v * 1000), 1000))
    return out


def _real_valued(e: Expr, x: Expr) -> bool:
    """e is real at real x: no I, only real functions (sample check of the imaginary part)."""
    if _core.has_imaginary(e):
        return False
    vals = [_num(e, x, p) for p in _samples(n=7)]
    vals = [v for v in vals if v is not None]
    return any(abs(v.imag) <= 1e-12 * max(1.0, abs(v)) for v in vals)


def _terms(F: Expr):
    return list(F.args) if F.kind == "add" else [F]


def _split(t: Expr, x: Expr):
    """(constant coefficient, [x-dependent factors]) of a product term."""
    c, rest = number(1), []
    for f in (t.args if t.kind == "mul" else [t]):
        if _depends(f, x):
            rest.append(f)
        else:
            c = c * f
    return c, rest


def _ratio(a: Expr, b: Expr):
    """a/b as a Fraction when it is a rational number, else None."""
    q = together(a / b)
    if q.is_number():
        try:
            return Fraction(str(q))
        except ValueError:
            return None
    return None


# ---------------------------------------------------------------------------------------------- angles

def _linear_parts(arg: Expr, x: Expr):
    """(a, b) with arg = a x + b (a, b free of x), else None."""
    e = expand(arg)
    try:
        cs = coefficients(e, x)
    except Exception:  # noqa: BLE001
        return None
    if set(cs) - {0, 1} or 1 not in cs:
        return None
    return cs[1], cs.get(0, number(0))


def _angle(B: Expr, x: Expr):
    """u linear in x such that every trigonometric atom of B has an argument that is an integer multiple of u
    (the largest such u), else None."""
    atoms = [n for n in _nodes(B) if n.kind == "call" and n.name in _CIRC and _depends(n, x)]
    if not atoms:
        return None
    lin = []
    for n in atoms:
        lp = _linear_parts(n.args[0], x)
        if lp is None:
            return None
        lin.append((n, lp))
    a0, b0 = lin[0][1]
    qs = []
    for n, (a, b) in lin:
        q = _ratio(a, a0)
        if q is None or together(b - q * b0) != 0:      # the constant parts must follow the same multiples
            return None
        qs.append(q)
    from math import gcd
    num_g, den_l = 0, 1
    for q in qs:
        den_l = den_l * q.denominator // gcd(den_l, q.denominator)
    for q in qs:
        num_g = gcd(num_g, abs(int(q * den_l)))
    g = Fraction(num_g, den_l)
    return expand(rational(g.numerator, g.denominator) * (a0 * x + b0))


def _reduced(B: Expr) -> Expr:
    """B with numerator and denominator (in sin and cos) reduced to multiple angles (sin x cos x -> sin(2x)/2)."""
    from .trig import trig_reduce
    try:
        N, D = fraction(together(_sin_cos_form(B)))
        return together(trig_reduce(expand(N)) / trig_reduce(expand(D)))
    except Exception:  # noqa: BLE001
        return B


_R = symbol("wsRealR")      # stands for sqrt(1 + t^2) = 1/cos(u) (cos u > 0)


def _to_t(B: Expr, x: Expr, u: Expr):
    """B as a rational function of t = tan(u) when every trigonometric atom has an argument m u (m an integer)
    and B is invariant under u -> u + pi (sin u = t/r, cos u = 1/r with r^2 = 1 + t^2, and r must cancel),
    else None. The identity then holds for every u where both sides are defined."""
    memo = {}
    T, R = _T, _R
    s1, c1 = T / R, 1 / R

    def sc(m):                                  # (sin(m u), cos(m u)) through s1, c1
        z = expand((c1 + I * s1) ** abs(m))
        re_ = expand((z + _conj(z)) / 2)
        im_ = expand((z - _conj(z)) / (2 * I))
        return (im_ if m >= 0 else -im_), re_

    def visit(n):
        if n in memo:
            return memo[n]
        out = n
        if n.kind == "call" and n.name in _CIRC and _depends(n, x):
            q = _ratio(expand(n.args[0]), u)
            if q is None or q.denominator != 1:
                raise ValueError("not a multiple")
            sv, cv = sc(int(q))
            out = {"sin": sv, "cos": cv, "tan": sv / cv, "sec": 1 / cv, "csc": 1 / sv, "cot": cv / sv}[n.name]
        elif n.args and n.kind in ("add", "mul", "pow", "call"):
            new = [visit(a) for a in n.args]
            if any(a is not b for a, b in zip(new, n.args)):
                out = _rebuild(n, new)
        memo[n] = out
        return out
    try:
        E = together(visit(B))
    except (ValueError, ZeroDivisionError):
        return None
    if _depends(E, x):
        return None
    N, D = fraction(E)

    def split_r(P):                             # P mod r^2 - (1 + t^2) = P0 + r P1
        if not _depends(P, R):
            return P, number(0)
        cs = coefficients(expand(P), R)
        p0, p1 = number(0), number(0)
        for k, v in cs.items():
            term = v * (1 + T ** 2) ** (k // 2)
            if k % 2:
                p1 = p1 + term
            else:
                p0 = p0 + term
        return expand(p0), expand(p1)
    n0, n1 = split_r(N)
    d0, d1 = split_r(D)
    if n1 == 0 and d1 == 0:
        return together(n0 / d0)
    if n0 == 0 and d0 == 0:
        return together(n1 / d1)
    return None


def _conj(e: Expr) -> Expr:
    """The complex conjugate for real symbols."""
    if not _core.has_imaginary(e):
        return e
    from .risch import _conj as rconj
    return rconj(e)


def _rebuild(n: Expr, args) -> Expr:
    from .api import rebuild
    return rebuild(n, args)


def _from_t(R: Expr, u: Expr) -> Expr:
    """A rational function of t = tan(u) written in sin(2u), cos(2u) (numerator and denominator homogenised
    to an even degree in sin u, cos u, then reduced): exact for every u with cos u != 0."""
    from .trig import trig_reduce
    N, D = fraction(together(R))
    dn = _deg(N)
    dd = _deg(D)
    d = max(dn, dd)
    d += d % 2
    s, c = sin(u), cos(u)

    def hom(P, deg):
        cs = coefficients(expand(P), _T) if _depends(P, _T) else {0: P}
        return expand(sum((v * s ** k * c ** (d - k) for k, v in cs.items()), number(0)))
    Nh, Dh = trig_reduce(hom(N, dn)), trig_reduce(hom(D, dd))
    return together(Nh / Dh)


def _normal_ratio(r: Expr) -> Expr:
    """A ratio of trigonometric polynomials with the constant term of the denominator scaled to 1 (radicals
    rationalised), or as it is when that is not shorter."""
    from .definite import simp
    n, d = fraction(together(r))
    c0 = None
    for t in _terms(expand(d)):
        if t.is_number() or not free_symbols(t):
            c0 = t if c0 is None else c0 + t
    if c0 is None or c0 == 0:
        return r
    def scaled(p):
        return _add([simp(together(t.args[0] / c0)) * _prod(t.args[1:]) if t.kind == "mul" and not free_symbols(t.args[0])
                     else (simp(together(t / c0)) if not free_symbols(t) else t / c0) for t in _terms(expand(p))])
    try:
        alt = scaled(n) / scaled(d)
    except Exception:  # noqa: BLE001
        return r
    return alt if _core.leaf_count(alt) <= _core.leaf_count(r) else r


def _prod(fs):
    out = number(1)
    for f in fs:
        out = out * f
    return out


def _deg(P: Expr) -> int:
    if not _depends(P, _T):
        return 0
    return max(coefficients(expand(P), _T))


def _poly_coeffs(P: Expr):
    cs = coefficients(expand(P), _T) if _depends(P, _T) else {0: P}
    return cs


def _positive_everywhere(P: Expr) -> bool:
    """The polynomial P(t) (numeric coefficients) is positive on the real line (no real root, positive
    leading coefficient, even degree), decided numerically with a margin."""
    import mpmath as mp
    cs = _poly_coeffs(P)
    n = max(cs)
    try:
        vals = [complex(evaluate(cs.get(k, number(0)), backend="arb", digits=30)) for k in range(n, -1, -1)]
    except Exception:  # noqa: BLE001
        return False
    if any(abs(v.imag) > 1e-20 for v in vals):
        return False
    vals = [v.real for v in vals]
    if n % 2 or vals[0] <= 0:
        return False
    if n == 0:
        return vals[0] > 0
    with mp.workdps(40):
        try:
            roots = mp.polyroots([mp.mpf(v) for v in vals], maxsteps=200, extraprec=80)
        except Exception:  # noqa: BLE001
            return False
    return all(abs(mp.im(r)) > 1e-12 * max(1, abs(r)) for r in roots)


# ---------------------------------------------------------------------------------------------- logarithms

def _sign_pattern(B: Expr, x: Expr):
    """("pos" | "neg" | "mixed" | None) of the real function B at sample points."""
    vals = []
    for p in _samples(n=37):
        v = _num(B, x, p)
        if v is None:
            continue
        if abs(v.imag) > 1e-10 * max(1.0, abs(v)):
            continue                    # B not real here (outside the real domain of the integrand)
        vals.append(v.real)
    if not vals:
        return None
    if all(v > 0 for v in vals):
        return "pos"
    if all(v < 0 for v in vals):
        return "neg"
    return "mixed"


def _sin_cos_form(e: Expr) -> Expr:
    """e with tan, sec, csc, cot written through sin and cos."""
    memo = {}

    def visit(n):
        if n in memo:
            return memo[n]
        out = n
        if n.args and n.kind in ("add", "mul", "pow", "call"):
            new = [visit(a) for a in n.args]
            if any(a is not b for a, b in zip(new, n.args)):
                out = _rebuild(n, new)
        if out.kind == "call" and out.name in ("tan", "sec", "csc", "cot"):
            a = out.args[0]
            out = {"tan": sin(a) / cos(a), "sec": 1 / cos(a), "csc": 1 / sin(a), "cot": cos(a) / sin(a)}[out.name]
        memo[n] = out
        return out
    return visit(e)


def _square_reduced(B: Expr) -> Expr:
    """B^2 as a ratio of trig_reduce'd sin/cos polynomials, with the content removed (log(B^2) up to a
    constant)."""
    from .trig import trig_reduce
    N, D = fraction(together(_sin_cos_form(B)))
    N2, D2 = trig_reduce(expand(N ** 2)), trig_reduce(expand(D ** 2))
    r = together(N2 / D2)
    n, d = fraction(r)
    # drop a common numerical content (a constant inside log is an additive constant)
    cn = _content(n)
    cd = _content(d)
    if cn is not None and cd is not None:
        r = together((n / cn) / (d / cd))
    return r


def _content(p: Expr):
    """The rational content of a sum (gcd of the numerical coefficients), else None."""
    from math import gcd
    ts = _terms(expand(p))
    nums, dens = [], []
    for t in ts:
        c = t if t.is_number() else (t.args[0] if t.kind == "mul" and t.args[0].is_number() else number(1))
        try:
            q = Fraction(str(c))
        except ValueError:
            return None
        nums.append(abs(q.numerator))
        dens.append(q.denominator)
    g = 0
    for v in nums:
        g = gcd(g, v)
    from math import lcm
    L = 1
    for v in dens:
        L = lcm(L, v)
    if g == 0:
        return None
    return rational(g, L)


def _atanh_form(c: Expr, B2: Expr, x: Expr):
    """c/2 log(B2) as c atanh(w) when B2 = (1 + w)/(1 - w) (or its inverse) for w = +-sin, +-cos of a linear
    argument (|w| <= 1 everywhere): else None."""
    n, d = fraction(together(B2))
    w = together((n - d) / (n + d))
    if w.kind == "mul" and w.args[0] == -1:
        inner = together(-w)
        sgn = -1
    else:
        inner, sgn = w, 1
    if inner.kind == "call" and inner.name in ("sin", "cos") and _linear_parts(inner.args[0], x) is not None:
        return c * sgn * atanh(inner)
    return None


def _real_logs(F: Expr, x: Expr):
    """F with its logarithms of real, sign-changing trigonometric functions made real: (new F, changed)."""
    logs, rest = [], []
    for t in _terms(F):
        c, fs = _split(t, x)
        if len(fs) == 1 and fs[0].kind == "call" and fs[0].name == "log" and not _core.has_imaginary(c) \
                and not _core.has_imaginary(fs[0].args[0]):
            logs.append([c, fs[0].args[0]])
        else:
            rest.append(t)
    if not logs or not any(_transcendental(a, x) for _, a in logs):
        return F, False
    # merge logarithms whose coefficients have rational ratios (integer exponents after scaling)
    groups = []
    for c, a in logs:
        for g in groups:
            q = _ratio(c, g[0])
            if q is not None:
                g[1].append((q, a))
                break
        else:
            groups.append([c, [(Fraction(1), a)]])
    changed = False
    out = list(rest)
    for c0, items in groups:
        from math import lcm
        L = 1
        for q, _ in items:
            L = lcm(L, q.denominator)
        c = c0 / L
        B = number(1)
        for q, a in items:
            B = B * a ** int(q * L)
        B = together(B)
        trig = _transcendental(B, x)
        pat = _sign_pattern(B, x)
        if not trig or pat == "pos" or pat is None:
            if len(items) > 1 and trig and pat == "pos":
                out.append(c * log(B))
                changed = True
            else:
                out += [c0 * q * log(a) for q, a in items]
            continue
        changed = True
        if pat == "neg":
            out.append(c * log(together(-B)))
            continue
        B2 = _square_reduced(B)
        at = _atanh_form(c, B2, x)
        if at is not None:
            out.append(at)
            continue
        cands = [B2, together(B ** 2), B ** 2]
        out.append(c / 2 * log(min(cands, key=_core.leaf_count)))
    return _add(out), changed


def _add(ts):
    total = number(0)
    for t in ts:
        total = total + t
    return total


# ---------------------------------------------------------------------------------------------- arctangents

def _jeffrey(k: Expr, u: Expr) -> Expr:
    """atan(k tan(u)) for k > 0, continuous on the real line: u + atan((k - 1) sin 2u/((1 + k) + (1 - k) cos 2u))."""
    if together(k - 1) == 0:
        return u
    from .definite import simp
    a = simp(together((k - 1) / (k + 1)))      # atan(k tan u) - u = atan(a sin 2u/(1 - a cos 2u)), |a| < 1
    return u + atan(a * sin(2 * u) / (1 - a * cos(2 * u)))


def _continuous_atan_poly(P: Expr, u: Expr):
    """atan(P(tan u)) for a polynomial P, continuous on the real line (the jumps at u = pi/2 + k pi removed
    for odd degree), as an expression in u: None when no suitable k is found."""
    n = _deg(P)
    if n == 0 or n % 2 == 0:
        return atan(substitute(P, {_T: tan(u)})) if n else None
    lc = _poly_coeffs(P)[n]
    try:
        lcv = complex(evaluate(lc, backend="arb", digits=20)).real
    except Exception:  # noqa: BLE001
        return None
    sgn = 1 if lcv > 0 else -1
    for kq in (Fraction(1), Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 16), Fraction(2),
               Fraction(4), Fraction(1, 64)):
        k = rational(kq.numerator, kq.denominator) * sgn
        if n == 1 and together(P - _poly_coeffs(P)[1] * _T) == 0:
            kk = _poly_coeffs(P)[1]              # P = a t: atan(a tan u) directly
            if sgn > 0:
                return _jeffrey(kk, u)
            return -_jeffrey(together(-kk), u)
        Q = expand(1 + k * _T * P)
        if not _positive_everywhere(Q):
            continue
        rest = together((P - k * _T) / Q)
        main = _jeffrey(rational(kq.numerator, kq.denominator), u)
        return (main if sgn > 0 else -main) + atan(_normal_ratio(_from_t(rest, u)))
    return None


def _atan_jumps(B: Expr, f: Expr, x: Expr) -> bool:
    """atan(B) jumps (B passes through infinity with a sign change) at a point of a sample grid over two
    periods where f is finite."""
    import math
    grid = [k / 64 for k in range(-404, 405)]
    prev = None
    for v in grid:
        bv = _num(B, x, rational(round(v * 6400), 6400))
        if bv is None or abs(bv.imag) > 1e-9 * max(1.0, abs(bv)):
            prev = None
            continue
        a = math.atan(bv.real)
        if prev is not None and abs(a - prev[1]) > 2.0:
            mid = (prev[0] + v) / 2
            fv = _num(f, x, rational(round(mid * 6400), 6400))
            if fv is not None and abs(fv) < 1e8:
                return True
        prev = (v, a)
    return False


def _real_atans(F: Expr, f: Expr, x: Expr):
    """F with its arctangents of rational functions of tan(u) made continuous: (new F, changed)."""
    from .risch import _log_to_atan
    out, changed = [], False
    for t in _terms(F):
        c, fs = _split(t, x)
        if not (len(fs) == 1 and fs[0].kind == "call" and fs[0].name == "atan" and _has_trig(fs[0].args[0])) \
                or _core.has_imaginary(c):
            out.append(t)
            continue
        if not _atan_jumps(fs[0].args[0], f, x):
            out.append(t)
            continue
        B = _reduced(fs[0].args[0])
        ang = _angle(B, x)
        if ang is None:
            out.append(t)
            continue
        u = ang
        R = _to_t(B, x, u)
        if R is None:
            u = expand(u / 2)
            R = _to_t(B, x, u)
        if R is None:
            out.append(t)
            continue
        N, D = fraction(R)
        # the arctangent as a sum of arctangents of polynomials in t (Rioboo): atan(N/D) = LogToAtan(N, D)/2
        try:
            L = _log_to_atan(expand(N), expand(D), _T) if _depends(D, _T) else 2 * atan(R)
        except Exception:  # noqa: BLE001
            out.append(t)
            continue
        pieces = []
        ok = True
        for lt in _terms(expand(L)):
            lc, lf = _split(lt, _T)
            if len(lf) != 1 or lf[0].kind != "call" or lf[0].name != "atan":
                ok = False
                break
            P = lf[0].args[0]
            fp, gp = fraction(together(P))
            if _depends(gp, _T):
                ok = False
                break
            g = _continuous_atan_poly(P, u)
            if g is None:
                ok = False
                break
            pieces.append(lc * g)
        if not ok:
            out.append(t)
            continue
        out.append(c / 2 * _add(pieces))
        changed = True
    return _add(out), changed


# ---------------------------------------------------------------------------------------------- checks

def _check(G: Expr, F: Expr, f: Expr, x: Expr, exact: bool = True) -> bool:
    """G' = f (numerically at three points, then exactly unless exact=False), G real where f is, and no jumps
    where f is finite; the cheap numerical tests first. exact=False when G differs from the verified F only by
    log(B) -> log(-B) or log(B^2)/2, which have the same derivative B'/B identically."""
    from .calculus import is_zero
    from .api import time_limit
    d = diff(G, x) - f
    for p in (rational(37, 100), rational(-113, 100), rational(29, 10)):
        v, fv = _num(d, x, p), _num(f, x, p)
        if v is not None and fv is not None and abs(v) > 1e-8 * max(1.0, abs(fv)):
            return False
    pts = _samples(n=29)
    reals = 0
    for p in pts:
        fv = _num(f, x, p)
        if fv is None or abs(fv.imag) > 1e-12 * max(1.0, abs(fv)):
            continue                    # outside the real domain of f
        v = _num(G, x, p)
        if v is None:
            continue
        if abs(v.imag) > 1e-9 * max(1.0, abs(v)):
            return False
        reals += 1
    if reals < 3:
        return False
    # no jump where the integrand is finite: dense one-sided checks over two periods
    fine = [rational(k, 7) for k in range(-50, 51)]
    for p in fine:
        fv = _num(f, x, p)
        if fv is None or abs(fv) > 1e6 or abs(fv.imag) > 1e-12 * max(1.0, abs(fv)):
            continue
        a, b = _num(G, x, p - rational(1, 10 ** 7)), _num(G, x, p + rational(1, 10 ** 7))
        if a is None or b is None:
            continue
        if abs(a - b) > 1e-3 * max(1.0, abs(fv)):
            return False
    if not exact:
        return True
    try:
        with time_limit(6.0):
            return is_zero(d, positive=True)
    except Exception:  # noqa: BLE001
        return False


# ---------------------------------------------------------------------------------------------- entry

def real_continuous(F: Expr, f: Expr, x: Expr) -> Expr:
    """F (an antiderivative of the real trigonometric integrand f) made real and continuous where f is (see
    the module docstring); F itself when nothing changes or the new form cannot be verified."""
    try:
        if not any(n.kind == "call" and n.name == "log" and _transcendental(n.args[0], x) for n in _nodes(F)) \
                and not _has_trig(F) or not _real_valued(f, x):
            return F
        G, ch1 = _real_logs(expand(F) if F.kind == "mul" else F, x)
        G, ch2 = _real_atans(G, f, x)
        if not (ch1 or ch2):
            return F
        if _check(G, F, f, x, exact=ch2):
            return _tidy(G, x)
    except Exception:  # noqa: BLE001 - an optional improvement
        return F
    return F


def real_log_form(F: Expr, f: Expr, x: Expr) -> Expr:
    """``integrate(..., real=True)``: every log(u) of F with u real-valued (no i) that is negative at a real point
    where the integrand f is real and finite is written log(u^2)/2 (= log|u|, the same derivative u'/u): so
    integrate(1/x, x, real=True) = log(x^2)/2, real on both sides of 0. By default (real=False) integrate keeps
    log(x), Mathematica's convention (complex for x < 0 by a constant i pi). The new form is checked numerically
    (derivative equal to f where it was changed); F itself when nothing changes or the check fails."""
    try:
        if _core.has_imaginary(f):
            return F
        pts = [p for p in _samples(n=31) + [rational(-1, 3), rational(-5, 2), rational(1, 3), rational(5, 2)]]
        good = []
        for p in pts:
            fv = _num(f, x, p)
            if fv is None or abs(fv) > 1e8 or abs(fv.imag) > 1e-12 * max(1.0, abs(fv)):
                continue
            good.append(p)
        if not good:
            return F
        memo = {}
        changed = []

        def visit(n):
            if n in memo:
                return memo[n]
            out = n
            if n.args and _depends(n, x):
                new = [visit(a) for a in n.args]
                if any(a is not b for a, b in zip(new, n.args)):
                    out = _rebuild(n, new)
                if out.kind == "call" and out.name == "log" and len(out.args) == 1:
                    u = out.args[0]
                    if not _core.has_imaginary(u) and _depends(u, x):
                        for p in good:
                            v = _num(u, x, p)
                            if v is not None and abs(v.imag) <= 1e-12 * max(1.0, abs(v)) and v.real < 0:
                                out = log(u ** 2) / 2
                                changed.append(p)
                                break
            memo[n] = out
            return out
        G = visit(F)
        if not changed:
            return F
        d = diff(G, x) - f
        for p in changed[:3] + good[:2]:
            v, fv = _num(d, x, p), _num(f, x, p)
            if v is None or fv is None or abs(v) > 1e-8 * max(1.0, abs(fv)):
                return F
        return G
    except Exception:  # noqa: BLE001 - an optional presentation
        return F


def _tidy(G: Expr, x: Expr) -> Expr:
    """Drop additive constants."""
    if G.kind == "add":
        return _add([t for t in G.args if _depends(t, x)])
    return G


# ---------------------------------------------------------------------------------------------- presentation

def present_reciprocal(G: Expr) -> Expr:
    """G with cos(u)^-n written sec(u)^n, sin(u)^-n csc(u)^n, and sin(u)^a sec(u)^b (a <= b) as
    tan(u)^a sec(u)^(b - a) (likewise cot, csc), when that is not longer (for integrands given with sec, csc,
    cot); G itself otherwise."""
    from .api import cot as cot_, csc as csc_, sec as sec_
    memo = {}

    def visit(n):
        if n in memo:
            return memo[n]
        out = n
        if n.args and n.kind in ("add", "mul", "pow", "call"):
            new = [visit(a) for a in n.args]
            if any(a is not b for a, b in zip(new, n.args)):
                out = _rebuild(n, new)
        if out.kind == "pow" and out.args[0].kind == "call" and out.args[0].name in ("cos", "sin", "tan") \
                and out.args[1].is_number():
            try:
                k = Fraction(str(out.args[1]))
            except ValueError:
                k = None
            if k is not None and k < 0 and k.denominator == 1:
                h = {"cos": sec_, "sin": csc_, "tan": cot_}[out.args[0].name]
                out = h(out.args[0].args[0]) ** int(-k)
        if out.kind == "mul":
            out = _merge_tan(out, sec_, csc_, cot_)
        memo[n] = out
        return out
    try:
        H = visit(G)
    except Exception:  # noqa: BLE001
        return G
    return H if _core.leaf_count(H) <= _core.leaf_count(G) else G


def _merge_tan(m: Expr, sec_, csc_, cot_) -> Expr:
    """sin(u)^a sec(u)^b -> tan(u)^a sec(u)^(b - a) for 0 < a <= b; cos(u)^a csc(u)^b -> cot(u)^a csc(u)^(b - a)."""
    pw = {}
    rest = []
    for f in m.args:
        base, e = (f.args[0], f.args[1]) if f.kind == "pow" else (f, number(1))
        if base.kind == "call" and base.name in ("sin", "cos", "sec", "csc") and e.is_number():
            try:
                k = Fraction(str(e))
            except ValueError:
                k = None
            if k is not None and k.denominator == 1:
                pw[(base.name, base.args[0])] = pw.get((base.name, base.args[0]), 0) + int(k)
                continue
        rest.append(f)
    changed = False
    for u in {a for (_, a) in pw}:
        for num, rec, new in (("sin", "sec", tan), ("cos", "csc", cot_)):
            a, b = pw.get((num, u), 0), pw.get((rec, u), 0)
            if 0 < a <= b:
                pw[(num, u)] = 0
                pw[(rec, u)] = b - a
                rest.append(new(u) ** a)
                changed = True
    if not changed:
        return m
    out = _prod(rest)
    for (name, u), k in pw.items():
        if k:
            out = out * {"sin": sin, "cos": cos, "sec": sec_, "csc": csc_}[name](u) ** k
    return out
