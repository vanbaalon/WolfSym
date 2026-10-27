"""Closed forms of sums and products over k = a .. b with symbolic or infinite bounds (script sum and
product, Mathematica's Sum and Product):

- a summand with a constant ratio f(k + 1)/f(k) = r (geometric terms c r^k): f(a) (1 - r^(b - a + 1))/(1 - r);
- a polynomial summand: the polynomial S(n) of degree d + 1 (Faulhaber, by exact interpolation);
- a rational summand: partial fractions in k over Q, sum_k 1/(k + r)^m written with polygamma,
  then polygamma at integers and half-integers in closed form (zeta at even integers through
  Bernoulli numbers, harmonic sums) and shifts by integers merged (1/(k (k + 1)) gives 1 - 1/(n + 1));
- a hypergeometric term (t(k + 1)/t(k) rational in k: factorials, binomials, pochhammer, Gamma, c^k):
  c pFq(a; b; X) after normalising the start, closed by Chu-Vandermonde, Gauss, Kummer, Saalschütz, Dixon or
  Dougall when their preconditions are decided, else the pFq head; finite sums by Gosper's algorithm and
  (definite sums with natural boundaries) Zeilberger's algorithm with Petkovšek's Hyper
  (wolfsymb.hypergeom.recognize, HG-11); every such closed form is checked exactly or numerically;
- a product of a rational term whose numerator and denominator split into linear factors over Q:
  lc^(b - a + 1) prod pochhammer(a + r, b - a + 1), factorial(...) when a + r is a positive integer.

Infinite sums must converge: a rational summand needs degree(den) >= degree(num) + 2 and the
1/(k + r) residues summing to 0; a geometric one |r| < 1 when r is a number (a symbolic ratio gives
the value, as Mathematica's Sum does). Anything else raises UnsupportedDomainError.
"""

from __future__ import annotations

from fractions import Fraction
from math import factorial

from . import api
from ._core import Expr
from .errors import UnsupportedDomainError

__all__ = ["closed_sum", "closed_product"]


def _is_inf(v) -> bool:
    return v is api.oo or (not isinstance(v, Expr) and str(v) == "oo")


def _free(e, k) -> bool:
    return k not in api.free_symbols(e)


def _q(e):
    """A rational number as a Fraction, else None."""
    if isinstance(e, Expr) and e.is_number():
        try:
            return Fraction(str(e))
        except ValueError:
            return None
    return None


def _num(q: Fraction) -> Expr:
    return api.rational(q.numerator, q.denominator)


# ---------------------------------------------------------------- sums

def closed_sum(f, k, a, b, assume=None):
    """sum_{k = a}^{b} f with symbolic a, b, or b = oo. assume: conditions on the parameters (a string such as
    "n > 1" or comparison expressions) used to decide the convergence of classical summation theorems."""
    a = a if _is_inf(a) or isinstance(a, Expr) else api._as_expr(a)
    b = b if _is_inf(b) or isinstance(b, Expr) else api._as_expr(b)
    bounds = _assumption_bounds(assume) if assume is not None else _symbol_bounds(f)
    if bounds:
        from .hypergeom import recognize
        tok = recognize.ASSUME.set(bounds)
        try:
            r = _closed_sum(f, k, a, b, assume)
        finally:
            recognize.ASSUME.reset(tok)
    else:
        r = _closed_sum(f, k, a, b, assume)
    if isinstance(r, Expr) and api._core.has_imaginary(r) and not api._core.has_imaginary(api._as_expr(f)):
        try:
            rr = _polar_real(r)                 # (1 + I)^n/2 + (1 - I)^n/2 -> 2^(n/2) cos(pi n/4)
        except Exception:  # noqa: BLE001
            rr = None
        if rr is not None and not api._core.has_imaginary(rr):
            r = rr
    if isinstance(r, Expr) and "polygamma" in api._core.function_names(r):
        from .trig import exact_values
        e = exact_values(r)                     # polygamma(1, 1/4) = pi^2 + 8 Catalan, polygamma(1, 3/4) = pi^2 - 8 Catalan
        if e is not r:
            r = api.together(e)
    return r


def _symbol_bounds(f) -> dict:
    """{symbol: (0, strict)} for the symbols of f declared positive (symbol(..., positive=True), script assume)."""
    out = {}
    try:
        for sym in api.free_symbols(api._as_expr(f)):
            if sym.assumptions & (1 << 1):
                out[sym] = (Fraction(0), True)
    except Exception:  # noqa: BLE001
        return {}
    return out


def _assumption_bounds(assume) -> dict:
    """{symbol: (lower bound, strict)} from assumptions of the form s > c, s >= c, c < s (c a rational number)."""
    from .calculus import _relations
    out, forms = {}, []
    for lhs, rhs, strict in _relations(assume):
        if rhs.kind == "symbol" and _q(lhs) is not None:          # c < s
            c = _q(lhs)
            old = out.get(rhs)
            if old is None or c > old[0] or (c == old[0] and strict):
                out[rhs] = (c, strict)
        forms.append((api.together(rhs - lhs), strict))         # rhs - lhs > 0 (or >= 0)
    out["forms"] = forms
    return out


def _closed_sum(f, k, a, b, assume=None):
    f = api.together(f)
    if _free(f, k):
        if _is_inf(b):
            if f == 0:
                return api.number(0)
            raise UnsupportedDomainError("the sum diverges (a constant summand over infinitely many terms)")
        return api.expand(f * (b - a + 1))
    r = api.together(api.substitute(f, {k: k + 1}) / f)
    if _free(r, k):
        return _geometric(f, k, a, b, r)
    num, den = api.fraction(f)
    if not (_polynomial(num, k) and _polynomial(den, k)):
        hit = _polynomial_geometric(f, k, a, b, r)
        if hit is not None:
            return hit
        try:
            hit = _hypergeometric(f, k, a, b)
        except UnsupportedDomainError:
            if _k_multiplier(f, k) is None:
                raise
            hit = None
        names = api._core.function_names(hit) if hit is not None else ()
        if hit is None or any(nm.startswith("hypergeometric") or nm in ("piecewise", "sum") for nm in names):
            alt = _multisection(f, k, a, b)       # binomial(n, 3k): the series multisection with roots of unity
            if alt is not None:
                return alt
        if hit is not None:
            return hit
        raise UnsupportedDomainError(f"no closed form for this sum: the summand is not rational in {k}, "
                                     "geometric, a polynomial times a geometric term, or a hypergeometric term "
                                     "with a closed form or a pFq value")
    if _free(den, k):
        if _is_inf(b):
            raise UnsupportedDomainError("the sum diverges (a polynomial summand)")
        return _polynomial_sum(f, k, a, b)
    return _rational_sum(f, k, a, b)


_SPECIAL_TERMS = ("binomial", "factorial", "pochhammer", "Gamma")


def _k_multiplier(f, k):
    """m >= 2 when every factorial-like argument depends on k only through m k (binomial(n, 2k), (3k)!), else
    None."""
    from math import gcd
    m = 0
    stack, seen = [f], set()
    while stack:
        e = stack.pop()
        if e in seen:
            continue
        seen.add(e)
        if e.kind == "call" and e.name in _SPECIAL_TERMS:
            for arg in e.args:
                if k in api.free_symbols(arg):
                    try:
                        cs = api.coefficients(api.expand(arg), k)
                    except Exception:  # noqa: BLE001
                        return None
                    if set(cs) - {0, 1}:
                        return None
                    c = _q(cs[1])
                    if c is None or c.denominator != 1:
                        return None
                    m = gcd(m, abs(int(c)))
        if e.kind in ("add", "mul", "pow", "call"):
            stack.extend(e.args)
    return m if m >= 2 else None


def _multisection(f, k, a, b):
    """sum_k f(k) with factorial-like arguments in m k (m >= 2: binomial(n, 2k), binomial(n, 3k + 1)): the series
    multisection sum_{j = 0 mod m} g(j) = (1/m) sum_s G(w^s), w = exp(2 pi I/m), G(z) = sum_j g(j) z^j with
    g(j) = f(j/m) (polynomial factors in j applied as (z d/dz)^p); the roots of unity are written in polar form, so
    (1 + w)^n becomes 2^n cos(n pi/m)-type terms. None when G has no closed form; the result is checked."""
    m = _k_multiplier(f, k)
    if m is None or _is_inf(a) or _q(a) is None:
        return None
    j, z = api.symbol("sumMsJ"), api.symbol("sumMsZ")
    g = api.together(api.substitute(f, {k: j / m}))
    poly, rest = api.number(1), api.number(1)
    for fac in (g.args if g.kind == "mul" else [g]):
        if _polynomial(fac, j) and j in api.free_symbols(fac):
            poly = poly * fac
        else:
            rest = rest * fac
    hi = b if _is_inf(b) else api.expand(m * b)
    try:
        H = closed_sum(rest * z ** j, j, api.expand(m * a), hi)
    except (UnsupportedDomainError, ArithmeticError, ZeroDivisionError):
        return None
    if any(n in api._core.function_names(H) for n in ("hypergeometric2F1", "hypergeometricPFQ", "Gamma", "sum")):
        return None
    # P(theta) H with theta = z d/dz
    P = api.expand(poly)
    G = api.number(0)
    cs = api.coefficients(P, j) if j in api.free_symbols(P) else {0: P}
    D = H
    for p in range(max(cs) + 1):
        if p in cs:
            G = G + cs[p] * D
        D = api.together(z * api.diff(D, z))
    total = api.number(0)
    for sidx in range(m):
        w = api.cos(2 * api.pi * sidx / m) + api.I * api.sin(2 * api.pi * sidx / m)
        total = total + api.substitute(G, {z: w})
    val = _polar_real(api.together(total / m))
    if val is None:
        return None
    val, start = _drop_shifted_zero_powers(val)
    if start == 0:
        return val if _check_multisection(val, f, k, a, b) else None
    # 0^(n - j) (j >= 1) vanish for n > j and are undefined below: the value holds from n = start on
    if not _check_multisection(val, f, k, a, b, start):
        return None
    syms = sorted(api.free_symbols(f) - {k}, key=str)
    if len(syms) != 1:
        return None
    return api.piecewise([(val, api.ge(syms[0], start))], default=api.function("sum", 4)(f, k, a, b))


def _drop_shifted_zero_powers(e):
    """(e without its terms carrying 0^(s - j) with j >= 1, the smallest s from which that is exact (0 when
    nothing was dropped)); 0^s itself (= [s = 0] for integers s >= 0) is kept."""
    ex = api.expand(e)
    terms = ex.args if ex.kind == "add" else [ex]
    keep, start = [], 0
    for t_ in terms:
        fs = t_.args if t_.kind == "mul" else [t_]
        drop = False
        for fc in fs:
            if fc.kind == "pow" and fc.args[0] == 0 and api.free_symbols(fc.args[1]):
                c0 = None
                try:
                    sym = next(iter(api.free_symbols(fc.args[1])))
                    cs = api.coefficients(api.expand(fc.args[1]), sym)
                    c0 = _q(cs.get(0, api.number(0)))
                    c1 = _q(cs.get(1, api.number(0)))
                except Exception:  # noqa: BLE001
                    c0 = None
                if c0 is not None and c0 < 0 and c1 == 1:
                    drop = True
                    start = max(start, int(-c0) + 1)
        if not drop:
            keep.append(t_)
    if start == 0:
        return e, 0
    return api.simplify(api.together(sum(keep, api.number(0)))), start


def _polar_real(e):
    """e with powers (u + I v)^E (u, v real constants, E symbolic) written |w|^E (cos(E t) + I sin(E t)), t the
    argument from the exact tables, then the imaginary part (zero) dropped; None when an argument is not exact."""
    from .trig import _inverse_value
    from .risch import _conj
    memo = {}

    def walk(x):
        if x in memo:
            return memo[x]
        out = x
        if x.args and x.kind in ("add", "mul", "pow", "call"):
            new = [walk(t) for t in x.args]
            if any(p is not q for p, q in zip(new, x.args)):
                out = api.rebuild(x, new)
        if out.kind == "pow" and not api.free_symbols(out.args[0]) and api.free_symbols(out.args[1]) \
                and api._core.has_imaginary(out.args[0]):
            base, E = out.args
            u = api.together((base + _conj(base)) / 2)
            v = api.together((base - _conj(base)) / (2 * api.I))
            mod2 = api.together(u ** 2 + v ** 2)
            if mod2 == 0:
                out = api.number(0) ** E
            else:
                uv = complex(api.evaluate(u, backend="arb", digits=20)).real
                if abs(uv) < 1e-30:
                    vv = complex(api.evaluate(v, backend="arb", digits=20)).real
                    theta = api.pi / 2 if vv > 0 else -api.pi / 2
                else:
                    t0 = _inverse_value("atan", api.together(v / u))
                    if t0 is None:
                        raise ValueError("argument")
                    theta = t0 if uv > 0 else t0 + api.pi
                out = api.sqrt(mod2) ** E * (api.cos(E * theta) + api.I * api.sin(E * theta))
        memo[x] = out
        return out
    try:
        r = api.expand(walk(e))
    except ValueError:
        return None
    re_ = api.together((r + _conj(r)) / 2)
    im_ = api.together((r - _conj(r)) / (2 * api.I))
    if im_ != 0:
        from .api import simplify
        if simplify(im_) != 0:
            return None
    return api.simplify(re_)


def _check_multisection(val, f, k, a, b, start: int = 0) -> bool:
    """val equals the sum at sample values: the bound symbol (if any) and the parameters at small integers
    (from start on)."""
    from .hypergeom.recognize import fold
    syms = sorted(api.free_symbols(f) - {k}, key=str)
    if not syms:
        return True
    ok = 0
    for nv in range(start, start + 9):
        sub = {s_: api.number(nv + i) for i, s_ in enumerate(syms)}
        try:
            hi = None if _is_inf(b) else int(str(api.together(api.substitute(b, sub))))
            lo = int(str(api.substitute(a, sub)))
            top = hi if hi is not None else lo + 60
            direct = api.number(0)
            for kk in range(lo, top + 1):
                direct = direct + fold(api.substitute(f, {**sub, k: api.number(kk)}))
            v = api.substitute(val, sub)
            dv = complex(api.evaluate(direct - v, backend="arb", digits=30))
        except Exception:  # noqa: BLE001
            continue
        if abs(dv) > 1e-20:
            return False
        ok += 1
    return ok >= 4


def _hypergeometric(f, k, a, b):
    """HG-11 (wolfsymb.hypergeom.recognize): a hypergeometric term (t(k + 1)/t(k) rational in k) as
    c pFq(a; b; X) with the classical summation theorems, Gosper's and Zeilberger's algorithms; None when it
    does not apply. A decided divergence raises."""
    from .hypergeom.recognize import hypergeometric_sum
    return hypergeometric_sum(f, k, a, b)


def _polynomial(e, k) -> bool:
    try:
        api.degree(api.expand(e), k)
        return all(_free(c, k) for c in api.coefficients(api.expand(e), k).values())
    except Exception:
        return False


def _geometric(f, k, a, b, r):
    fa = api.substitute(f, {k: a})
    if _is_inf(b):
        q = _q(r)
        if q is not None and abs(q) >= 1:
            raise UnsupportedDomainError(f"the sum diverges (ratio {r})")
        if q is None and r.is_number():
            mag = abs(complex(api.evaluate(r, backend="arb", digits=20)))
            if mag >= 1:
                raise UnsupportedDomainError(f"the sum diverges (ratio {r})")
        return api.together(fa / (1 - r))
    return api.together(fa * (1 - r ** (b - a + 1)) / (1 - r))


def _polynomial_geometric(f, k, a, b, r):
    """f = p(k) c^k with p a polynomial: sum = [c^k q(k)] from a to b + 1, where c q(k + 1) - q(k) = p(k)
    (c != 1) is solved degree by degree."""
    rn, rd = api.fraction(r)
    if not (_polynomial(rn, k) and _polynomial(rd, k)):
        return None
    dn, dd = api.degree(api.expand(rn), k), api.degree(api.expand(rd), k)
    if dn != dd:
        return None
    c = api.together(api.coeff(api.expand(rn), k, dn) / api.coeff(api.expand(rd), k, dd))
    if c == 1:
        return None
    p = api.together(f / _power(c, k))
    if not _polynomial(p, k):
        if c == -1 and _is_inf(b):
            return _alternating(p, k, a)
        return None
    p = api.expand(p)
    q = api.number(0)
    for j in range(api.degree(p, k), -1, -1):
        residual = api.expand(p - (c * api.substitute(q, {k: k + 1}) - q))
        q = q + api.together(api.coeff(residual, k, j) / (c - 1)) * k ** j
    F = lambda x: c ** x * api.substitute(q, {k: x})
    if _is_inf(b):
        cq = _q(c)
        if cq is not None and abs(cq) >= 1:
            raise UnsupportedDomainError(f"the sum diverges (ratio {c})")
        if cq is None and c.is_number() and abs(complex(api.evaluate(c, backend="arb", digits=20))) >= 1:
            raise UnsupportedDomainError(f"the sum diverges (ratio {c})")
        # a symbolic ratio: like the pure geometric series, the value for |c| < 1 (convergence is the caller's condition)
        return api.together(-F(a))
    return api.together(api.expand(F(b + 1) - F(a)))


def _power(c, k):
    """c^k in the canonical form of the core: a rational c = p/q as p^k q^(-k), (-1)^k split off."""
    q = _q(c)
    if q is None:
        return c ** k
    out = api.number(-1) ** k if q < 0 else api.number(1)
    if abs(q.numerator) != 1:
        out = out * api.number(abs(q.numerator)) ** k
    if q.denominator != 1:
        out = out * api.number(q.denominator) ** (-k)
    return out


def _alternating(R, k, a):
    """sum_{k >= a} (-1)^k R(k) for a rational R: even and odd k as two rational sums whose 1/k tails
    may cancel (sum (-1)^k/k converges)."""
    num, den = api.fraction(R)
    if not (_polynomial(num, k) and _polynomial(den, k)):
        return None
    if api.degree(api.expand(den), k) < api.degree(api.expand(num), k) + 1:
        raise UnsupportedDomainError("the sum diverges (the terms do not tend to 0)")
    qa = _q(a)
    if qa is None or qa.denominator != 1:
        return None
    j = api.symbol("sumJ")
    terms, residue = [], api.number(0)
    for parity, sign in ((0, 1), (1, -1)):
        start = (int(qa) + 1 - parity) // 2 if (int(qa) - parity) % 2 else (int(qa) - parity) // 2
        g = api.together(api.substitute(R, {k: 2 * j + parity}))
        poly, fractions = _partial_fractions(g, j)
        if poly != 0:
            return None
        for c, r, m in fractions:
            _check_pole(r, api.number(start), api.oo)
            terms.append((sign * c * api.number((-1) ** m) / factorial(m - 1), m - 1, api.number(start) + r))
            if m == 1:
                residue = residue + sign * c
    if api.together(residue) != 0:
        raise UnsupportedDomainError("the sum diverges (a 1/k tail)")
    return api.together(_polygammas(terms))


def _polynomial_sum(f, k, a, b):
    """sum of a polynomial: S(n) of degree d + 1 interpolated exactly from d + 2 partial sums."""
    d = api.degree(api.expand(f), k)
    n, j = api.symbol("sumN"), api.symbol("sumJ")
    g = api.substitute(f, {k: a + j})
    values, s = [], api.number(0)
    for m in range(d + 2):
        s = api.together(s + api.substitute(g, {j: api.number(m)}))
        values.append(s)
    S = api.number(0)
    pts = list(range(1, d + 3))
    for i, xi in enumerate(pts):
        term = values[i]
        for m, xm in enumerate(pts):
            if m != i:
                term = term * (n - xm) / (xi - xm)
        S = S + term
    return api.together(api.expand(api.substitute(api.expand(api.together(S)), {n: b - a + 1})))


def _quadratic_sum(c, d, a):
    """sum_{k = a}^{oo} c/(k^2 + d) for an integer a: c (pi s coth(pi s) - 1)/(2 d) over k >= 1 (s = sqrt(d); the value
    is even in s, so the branch is immaterial), plus the finitely many terms k = a .. 0 or minus k = 1 .. a - 1
    (partial fractions 1/(k^2 + s^2) = (1/(k - i s) - 1/(k + i s))/(2 i s) and psi(1 + i s) - psi(1 - i s) =
    i (pi coth(pi s) - 1/s))."""
    qa = _q(a)
    if qa is None or qa.denominator != 1:
        raise UnsupportedDomainError("no closed form for this sum: a symbolic start with a quadratic denominator")
    d = api.together(d)
    if d.kind == "pow" and d.args[1] == 2:
        s_ = d.args[0]
    else:
        s_ = api.sqrt(d)
    tail = (api.pi * s_ * api.coth(api.pi * s_) - 1) / (2 * d)
    m = int(qa)
    if m >= 1:
        for j in range(1, m):
            tail = tail - 1 / (j * j + d)
    else:
        tail = tail + 1 / d
        for j in range(1, -m + 1):
            tail = tail + 1 / (j * j + d)
    return c * tail


def _rational_sum(f, k, a, b):
    quad = [] if _is_inf(b) else None
    poly, fractions = _partial_fractions(f, k, quad)
    if _is_inf(b):
        num, den = api.fraction(f)
        if api.degree(api.expand(den), k) < api.degree(api.expand(num), k) + 2:
            raise UnsupportedDomainError("the sum diverges (the summand decays more slowly than 1/k^2)")
    out = api.number(0) if poly == 0 else _polynomial_sum(poly, k, a, b)
    for c, d in (quad or []):
        out = out + _quadratic_sum(c, d, a)
    residue = api.number(0)
    terms = []                                  # (coefficient, order m - 1, argument) of polygamma
    for c, r, m in fractions:
        _check_pole(r, a, b)
        sign = api.number((-1) ** m) / factorial(m - 1)
        terms.append((c * sign, m - 1, a + r))
        if not _is_inf(b):
            terms.append((-c * sign, m - 1, b + r + 1))
        elif m == 1:
            residue = residue + c
    if _is_inf(b) and api.together(residue) != 0:
        raise UnsupportedDomainError("the sum diverges (a 1/k tail)")
    return api.together(out + _polygammas(terms))


def _partial_fractions(f, k, quad=None):
    """f = poly + sum c/(k + r)^m: (poly, [(c, r, m)]). Terms c/(k^2 + d) (d free of k) are appended to the list
    ``quad`` as (c, d) when it is given; otherwise quadratic denominators are unsupported."""
    e = api.apart(f, k)
    poly, out = api.number(0), []
    for t in (e.args if e.kind == "add" else [e]):
        if _free(t, k) or _polynomial(t, k):
            poly = poly + t
            continue
        coef, base, m = api.number(1), None, 0
        for g in (t.args if t.kind == "mul" else [t]):
            if _free(g, k):
                coef = coef * g
            elif g.kind == "pow" and g.args[1].is_number() and _q(g.args[1]) < 0 and base is None:
                base, m = g.args[0], -int(_q(g.args[1]))
            else:
                raise UnsupportedDomainError(f"no closed form for this sum: the term {t} is not c/(k + r)^m")
        if (quad is not None and m == 1 and base is not None and _polynomial(base, k)
                and api.degree(api.expand(base), k) == 2 and api.coeff(api.expand(base), k, 1) == 0
                and api.coeff(api.expand(base), k, 2) == 1 and not _free(base, k)):
            quad.append((coef, api.coeff(api.expand(base), k, 0)))
            continue
        if base is None or not _polynomial(base, k) or api.degree(api.expand(base), k) != 1:
            raise UnsupportedDomainError(
                f"no closed form for this sum: the denominator {base} does not split into linear factors over Q")
        alpha, beta = api.coeff(api.expand(base), k, 1), api.coeff(api.expand(base), k, 0)
        out.append((api.together(coef / alpha ** m), api.together(beta / alpha), m))
    return poly, out


def _check_pole(r, a, b):
    """The summand 1/(k + r)^m has a pole inside the range when -r is an integer in [a, b]."""
    q, qa = _q(r), _q(a)
    if q is None or q.denominator != 1 or qa is None:
        return
    pole = -q
    qb = None if _is_inf(b) else _q(b)
    if pole >= qa and (_is_inf(b) or qb is None or pole <= qb):
        raise UnsupportedDomainError(f"the summand has a pole at k = {pole} inside the range")


# ---------------------------------------------------------------- polygamma in closed form

def _polygammas(terms):
    """sum c psi^(m)(x): arguments x = s + q with the same symbolic part s, the same m and q in the
    same class mod 1 are shifted to the smallest q (psi^(m)(x + 1) = psi^(m)(x) + (-1)^m m!/x^(m+1));
    numbers become closed forms where possible."""
    groups = {}
    for c, m, x in terms:
        x = api.together(x)
        s, q = _split_constant(x)
        key = (m, s, q - (q.numerator // q.denominator))
        groups.setdefault(key, []).append((c, q))
    out, merged = api.number(0), {}
    for (m, s, frac), items in groups.items():
        q0 = min(q for _, q in items)
        x0 = s + _num(q0)
        total_c = api.number(0)
        for c, q in items:
            total_c = total_c + c
            for i in range(int(q - q0)):        # psi(x0 + j) = psi(x0) + sum_{i < j} (-1)^m m!/(x0 + i)^(m + 1)
                out = out + c * api.number((-1) ** m * factorial(m)) / (x0 + i) ** (m + 1)
        merged[m, api.together(x0)] = api.together(total_c)
    # reflection: c (psi(1 - q) - psi(q)) = c pi cot(pi q) for numbers 0 < q < 1/2
    for (m, x), c in list(merged.items()):
        q = _q(x)
        if m == 0 and q is not None and 0 < q < Fraction(1, 2) and c != 0:
            partner = (0, _num(1 - q))
            if partner in merged and api.together(merged[partner] + c) == 0:
                out = out + merged[partner] * api.pi * _cot_pi(q)
                merged[m, x] = merged[partner] = api.number(0)
    for (m, x), c in merged.items():
        if c != 0:
            out = out + c * _polygamma(m, x)
    return out


def _cot_pi(q: Fraction):
    """cot(pi q) for 0 < q < 1/2."""
    known = {Fraction(1, 4): api.number(1), Fraction(1, 3): api.sqrt(api.number(3)) / 3,
             Fraction(1, 6): api.sqrt(api.number(3))}
    if q in known:
        return known[q]
    return api.cos(api.pi * _num(q)) / api.sin(api.pi * _num(q))


def _split_constant(x):
    """x = s + q with q a rational constant."""
    terms = x.args if x.kind == "add" else [x]
    q = Fraction(0)
    s = api.number(0)
    for t in terms:
        v = _q(t)
        if v is not None:
            q += v
        else:
            s = s + t
    return s, q


def _polygamma(m, x):
    """psi^(m)(x) in closed form at positive integers and half-integers; otherwise polygamma(m, x)."""
    q = _q(x)
    if q is None or q <= 0 or q.denominator > 2:
        return api.polygamma(m, x)
    if q.denominator == 1:
        n = int(q)
        if m == 0:
            return -api.EulerGamma + sum((api.rational(1, j) for j in range(1, n)), api.number(0))
        tail = sum((api.rational(1, j ** (m + 1)) for j in range(1, n)), api.number(0))
        return api.number((-1) ** (m + 1) * factorial(m)) * (_zeta(m + 1) - tail)
    n = int(q - Fraction(1, 2))                 # x = n + 1/2
    if m == 0:
        return (-api.EulerGamma - 2 * api.log(api.number(2))
                + sum((api.rational(2, 2 * j - 1) for j in range(1, n + 1)), api.number(0)))
    # psi^(m)(1/2) = (-1)^(m+1) m! (2^(m+1) - 1) zeta(m + 1); then the shift to n + 1/2
    out = api.number((-1) ** (m + 1) * factorial(m) * (2 ** (m + 1) - 1)) * _zeta(m + 1)
    for j in range(n):
        out = out + api.number((-1) ** m * factorial(m)) / api.rational(2 * j + 1, 2) ** (m + 1)
    return out


def _zeta(s: int):
    """zeta(s) for an integer s >= 2: rational multiples of pi^s at even s (Bernoulli numbers)."""
    if s % 2:
        return api.zeta(api.number(s))
    b = _bernoulli(s)
    c = Fraction((-1) ** (s // 2 + 1)) * b * Fraction(2 ** s, 2 * factorial(s))
    return _num(c) * api.pi ** s


def _bernoulli(n: int) -> Fraction:
    from math import comb
    B = [Fraction(1)]
    for m in range(1, n + 1):
        B.append(-sum(comb(m + 1, j) * B[j] for j in range(m)) / Fraction(m + 1))
    return B[n]


# ---------------------------------------------------------------- products

def _infinite_product(f, k, a):
    """prod_{k = a}^{oo} f for f rational in k whose numerator and denominator split into linear factors over Q(i):
    f = lc prod (k + r_i)^(e_i) converges to a non-zero value when the degrees agree, lc = 1 and the shifts balance
    (sum e_i r_i = 0), and then equals prod Gamma(a + r_i)^(-e_i) (Gauss's limit form of the Gamma function).
    Conjugate pairs Gamma(m + iy) Gamma(m - iy) are written with sinh (|Gamma(1 + iy)|^2 = pi y / sinh(pi y))."""
    a = a if isinstance(a, Expr) else api._as_expr(a)
    qa = _q(a)
    if qa is None or qa.denominator != 1:
        raise UnsupportedDomainError("infinite products are supported for an integer start")
    f = api.together(f)
    if _free(f, k):
        raise UnsupportedDomainError("the infinite product of a constant diverges or is trivial")
    num, den = api.fraction(f)
    lc, degree, s_re, s_im = Fraction(1), 0, Fraction(0), Fraction(0)
    pending = {}                                   # shift r -> net exponent in the product
    for poly, sign in ((num, 1), (den, -1)):
        fac = api.factor(api.expand(poly), gaussian=True)
        for g in (fac.args if fac.kind == "mul" else [fac]):
            base, e = (g.args[0], g.args[1]) if g.kind == "pow" and g.args[1].is_number() else (g, api.number(1))
            ee = int(_q(e)) * sign
            if _free(base, k):
                c = _q(base)
                if c is None:
                    raise UnsupportedDomainError("infinite product with a parameter-dependent constant factor")
                lc *= c ** ee
                continue
            if not _polynomial(base, k) or api.degree(api.expand(base), k) != 1:
                raise UnsupportedDomainError(
                    f"no closed form for this infinite product: the factor {base} is not linear in {k} over Q(i)")
            alpha, beta = api.coeff(api.expand(base), k, 1), api.coeff(api.expand(base), k, 0)
            ca = _q(alpha)
            if ca is None:
                raise UnsupportedDomainError("infinite product with a non-rational leading coefficient")
            lc *= ca ** ee
            r = api.together(beta / alpha)
            re_, im_ = _q(api.expand(api.re(r))), _q(api.expand(api.im(r)))
            if re_ is None or im_ is None:
                raise UnsupportedDomainError("infinite product with a non-Gaussian shift")
            degree += ee
            s_re += ee * re_
            s_im += ee * im_
            pending[r] = pending.get(r, 0) + ee
    if degree != 0 or lc != 1 or s_re != 0 or s_im != 0:
        raise UnsupportedDomainError("the infinite product diverges or tends to 0 (degrees, leading coefficient or "
                                     "shifts do not balance)")
    out, done, m = api.number(1), set(), int(qa)
    for r, ee in pending.items():
        if r in done or ee == 0:
            continue
        x0 = api.together(a + r)
        q = _q(x0)
        if q is not None:
            if q.denominator == 1 and q <= 0:
                raise UnsupportedDomainError("the product has a zero or pole factor")
            out = out * _gamma_number(q) ** (-ee)
            continue
        conj = api.together(api.conjugate(r))
        y = _q(api.expand(api.im(r)))
        if (conj != r and pending.get(conj, 0) == ee and _q(api.expand(api.re(r))) == 0 and m >= 1
                and y is not None and y != 0):
            done.add(conj)
            yy = _num(abs(y))
            # Gamma(m + iy) Gamma(m - iy) = pi y / sinh(pi y) prod_{j < m} (j^2 + y^2)
            val = api.pi * yy / api.sinh(api.pi * yy)
            for j in range(1, m):
                val = val * (j * j + yy * yy)
            out = out * val ** (-ee)
            continue
        out = out * api.gamma(x0) ** (-ee)
    return api.together(out)


def closed_product(f, k, a, b):
    """prod_{k = a}^{b} f with symbolic b: f = lc prod (k + r_i)^(e_i) over Q."""
    if _is_inf(b):
        return _infinite_product(f, k, a)
    f = api.together(f)
    count = api.expand(b - a + 1)
    if _free(f, k):
        return f ** count
    num, den = api.fraction(f)
    out = api.number(1)
    gammas = {}                              # Gamma(x) -> exponent: prod (k + r) = Gamma(b + r + 1)/Gamma(a + r)
    for poly, sign in ((num, 1), (den, -1)):
        fac = api.factor(api.expand(poly))
        for g in (fac.args if fac.kind == "mul" else [fac]):
            base, e = (g.args[0], g.args[1]) if g.kind == "pow" and g.args[1].is_number() else (g, api.number(1))
            if _free(base, k):
                out = out * (base ** e) ** (sign * count)
                continue
            if not _polynomial(base, k) or api.degree(api.expand(base), k) != 1:
                raise UnsupportedDomainError(
                    f"no closed form for this product: the factor {base} is not linear in {k} over Q")
            alpha, beta = api.coeff(api.expand(base), k, 1), api.coeff(api.expand(base), k, 0)
            r = api.together(beta / alpha)
            _check_product_zero(r, a, b, sign)
            ee = int(_q(e)) * sign
            out = out * alpha ** (count * ee)
            for x, s_ in ((api.together(b + r + 1), ee), (api.together(a + r), -ee)):
                gammas[x] = gammas.get(x, 0) + s_
    return api.together(out * _render_gammas(gammas, count))


def _render_gammas(gammas, count):
    """prod Gamma(x)^e with arguments differing by integers merged (Gamma(x + 1) = x Gamma(x)), then
    Gamma(s + c) as factorial(s + c - 1) for integers c, Gamma(X)/Gamma(q) with X - q = count as
    pochhammer(q, count), numbers in closed form."""
    groups = {}
    for x, e in gammas.items():
        if e:
            s, q = _split_constant(x)
            groups.setdefault((s, q - (q.numerator // q.denominator)), []).append((q, e))
    merged, out = {}, api.number(1)
    for (s, _), items in groups.items():
        q0 = min(q for q, _ in items)
        x0 = s + _num(q0)
        total = 0
        for q, e in items:
            total += e
            for t in range(int(q - q0)):             # Gamma(x0 + j) = Gamma(x0) prod_{t < j} (x0 + t)
                out = out * (x0 + t) ** e
        if total:
            merged[api.together(x0)] = merged.get(api.together(x0), 0) + total
    fact = api.function("factorial", 1)
    for x, e in sorted(merged.items(), key=lambda t: _q(t[0]) is not None):   # symbolic arguments first
        if e == 0 or x not in merged:
            continue
        q = _q(x)
        if q is None:
            partner = api.together(x - count)
            if merged.get(partner, 0) == -e and _q(partner) is not None and not (_q(partner).denominator == 1):
                out = out * api.function("pochhammer", 2)(partner, count) ** e
                del merged[partner]
                continue
            s, c = _split_constant(x)
            out = out * (fact(api.expand(x - 1)) if c.denominator == 1 else api.gamma(x)) ** e
        else:
            out = out * _gamma_number(q) ** e
    return out


def _gamma_number(q: Fraction):
    if q.denominator == 1:
        if q <= 0:
            raise UnsupportedDomainError(f"Gamma({q}) is infinite")
        return api.number(factorial(int(q) - 1))
    if q.denominator == 2:
        m = int(q - Fraction(1, 2))              # Gamma(m + 1/2)
        if m >= 0:
            return api.rational(factorial(2 * m), 4 ** m * factorial(m)) * api.sqrt(api.pi)
        return api.rational((-4) ** -m * factorial(-m), factorial(-2 * m)) * api.sqrt(api.pi)
    return api.gamma(_num(q))


def _check_product_zero(r, a, b, sign):
    q, qa, qb = _q(r), _q(a), _q(b)
    if q is not None and q.denominator == 1 and qa is not None and -q >= qa and (qb is None or -q <= qb):
        raise UnsupportedDomainError("the product has a zero factor inside the range" if sign > 0 else
                                     "the product has a pole inside the range")
