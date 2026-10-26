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

def closed_sum(f, k, a, b):
    """sum_{k = a}^{b} f with symbolic a, b, or b = oo."""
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
        hit = _hypergeometric(f, k, a, b)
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
        if cq is None or abs(cq) >= 1:
            if cq is not None or not c.is_number() or abs(complex(api.evaluate(c, backend="arb", digits=20))) >= 1:
                raise UnsupportedDomainError(f"the sum diverges (ratio {c})")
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


def _rational_sum(f, k, a, b):
    poly, fractions = _partial_fractions(f, k)
    if _is_inf(b):
        num, den = api.fraction(f)
        if api.degree(api.expand(den), k) < api.degree(api.expand(num), k) + 2:
            raise UnsupportedDomainError("the sum diverges (the summand decays more slowly than 1/k^2)")
    out = api.number(0) if poly == 0 else _polynomial_sum(poly, k, a, b)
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


def _partial_fractions(f, k):
    """f = poly + sum c/(k + r)^m: (poly, [(c, r, m)]); quadratic denominators are unsupported."""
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

def closed_product(f, k, a, b):
    """prod_{k = a}^{b} f with symbolic b: f = lc prod (k + r_i)^(e_i) over Q."""
    if _is_inf(b):
        raise UnsupportedDomainError("infinite products are not supported")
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
