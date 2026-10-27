"""Polynomial toolkit (plan-core C2): resultants and subresultants, gcd and lcm, division with remainder,
reduction by a list of polynomials, square-free factorisation, functional decomposition, interpolation and
exact real-root isolation.

The heavy arithmetic is FLINT's (``fmpq_mpoly``/``nmod_mpoly`` through ``_core``); the univariate algorithms
whose coefficients may be rational functions of other symbols (division, subresultants, interpolation) run
on coefficient lists over one of three coefficient rings: ``Fraction``, F_p, or Expr in canonical rational
form. Names in scripts are camelCase (``polynomialQuotient``, ``rootIntervals``, ...).
"""

from __future__ import annotations

from fractions import Fraction
from typing import NamedTuple

from . import _core
from . import api
from .errors import InternalError
from .api import (Expr, UnsupportedDomainError, _as_expr, coefficients, expand, factor, free_symbols,
                  gcd_poly, together)

__all__ = [
    "resultant", "discriminant", "subresultants", "polynomial_gcd", "polynomial_lcm", "polynomial_quotient",
    "polynomial_remainder", "polynomial_quotient_remainder", "polynomial_reduce", "factor_square_free",
    "decompose", "interpolating_polynomial", "root_intervals", "RootInterval",
]

resultant = api.resultant
discriminant = api.discriminant


# ---------------------------------------------------------------- coefficient rings

class _QQ:
    """Fractions."""

    zero, one = Fraction(0), Fraction(1)

    @staticmethod
    def conv(v):
        if isinstance(v, Expr):
            if not v.is_number():
                raise TypeError
            v = v.to_python()
            if isinstance(v, complex):
                raise TypeError
        return Fraction(v)

    add = staticmethod(lambda a, b: a + b)
    sub = staticmethod(lambda a, b: a - b)
    mul = staticmethod(lambda a, b: a * b)
    div = staticmethod(lambda a, b: a / b)
    neg = staticmethod(lambda a: -a)
    is_zero = staticmethod(lambda a: a == 0)

    @staticmethod
    def to_expr(a):
        return api.number(a)


class _ZP:
    """Integers modulo a prime."""

    def __init__(self, p):
        self.p = int(p)
        self.zero, self.one = 0, 1 % self.p

    def conv(self, v):
        if isinstance(v, Expr):
            if not v.is_number():
                raise TypeError
            v = v.to_python()
        v = Fraction(v)
        return v.numerator * pow(v.denominator, -1, self.p) % self.p

    def add(self, a, b): return (a + b) % self.p
    def sub(self, a, b): return (a - b) % self.p
    def mul(self, a, b): return a * b % self.p
    def div(self, a, b): return a * pow(b, -1, self.p) % self.p
    def neg(self, a): return -a % self.p
    def is_zero(self, a): return a == 0
    def to_expr(self, a): return api.number(int(a))


class _EE:
    """Expr in canonical rational form (coefficients may involve other symbols)."""

    zero, one = None, None

    @staticmethod
    def conv(v):
        return together(_as_expr(v))

    add = staticmethod(lambda a, b: together(a + b))
    sub = staticmethod(lambda a, b: together(a - b))
    mul = staticmethod(lambda a, b: together(a * b))
    div = staticmethod(lambda a, b: together(a / b))
    neg = staticmethod(lambda a: -a)

    @staticmethod
    def is_zero(a):
        return a.is_number() and a.to_python() == 0

    @staticmethod
    def to_expr(a):
        return a


_EE.zero, _EE.one = api.number(0), api.number(1)


def _ring_for(values, modulus=None):
    """The ring able to hold all values (Fractions unless a symbolic one occurs)."""
    if modulus is not None:
        return _ZP(modulus)
    try:
        for v in values:
            _QQ.conv(v)
        return _QQ
    except TypeError:
        return _EE


# ---------------------------------------------------------------- dense univariate lists

def _var(x):
    x = _as_expr(x)
    if not x.is_symbol():
        raise UnsupportedDomainError("the variable must be a symbol")
    return x


def _clist(p, x):
    """Coefficients of p in x, low to high (Expr), the zero polynomial being []."""
    p = expand(_as_expr(p))
    d = coefficients(p, x)
    if not d:
        return []
    if min(d) < 0:
        raise UnsupportedDomainError("the argument must be a polynomial in the variable")
    out = [api.number(0)] * (max(d) + 1)
    for k, c in d.items():
        out[k] = c
    return out


def _to_ring(R, cs):
    out = [R.conv(c) for c in cs]
    while out and R.is_zero(out[-1]):
        out.pop()
    return out


def _from_ring(R, cs, x):
    e = api.number(0)
    for k, c in enumerate(cs):
        if not R.is_zero(c):
            e = e + R.to_expr(c) * x**k
    return expand(e) if R is not _EE else e


def _divmod(R, a, b):
    """Quotient and remainder of coefficient lists over the field R."""
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    a = list(a)
    q = [R.zero] * max(len(a) - len(b) + 1, 0)
    lb = b[-1]
    while len(a) >= len(b) and a:
        c = R.div(a[-1], lb)
        k = len(a) - len(b)
        q[k] = c
        for i, bi in enumerate(b):
            a[k + i] = R.sub(a[k + i], R.mul(c, bi))
        a.pop()
        while a and R.is_zero(a[-1]):
            a.pop()
    return q, a


def _trim(R, cs):
    cs = list(cs)
    while cs and R.is_zero(cs[-1]):
        cs.pop()
    return cs


def _check_modulus(modulus):
    if modulus is not None and int(modulus) < 2:
        raise ValueError("modulus must be a prime")
    return None if modulus is None else int(modulus)


# ---------------------------------------------------------------- division

def polynomial_quotient_remainder(p, q, x, *, modulus=None) -> tuple[Expr, Expr]:
    """(quotient, remainder) of the polynomial division of p by q in x: p = a*q + r with deg_x r < deg_x q.

    Other symbols are coefficients in the field of rational functions (the leading coefficient of q is
    inverted), as Mathematica's ``PolynomialQuotient``/``PolynomialRemainder``. ``modulus=p`` divides over F_p.

    >>> x, a = symbols("x a")
    >>> polynomial_quotient_remainder(x**3 + 2*x + 1, x**2 - 1, x)
    (x, 3 * x + 1)
    """
    x, mod = _var(x), _check_modulus(modulus)
    if mod is None:
        try:   # univariate over Q: FLINT fmpq_poly_divrem
            pe, qe = _as_expr(p), _as_expr(q, x.context)
            if not (free_symbols(pe) | free_symbols(qe)) - {x}:
                return _core.polynomial_divrem_q(pe, qe, x)
        except (UnsupportedDomainError, InternalError):
            pass
        except Exception as err:  # division by zero keeps its Python type
            if type(err).__name__ == "DivisionByZeroError":
                raise ZeroDivisionError("polynomial division by zero") from None
            raise
    pc, qc = _clist(p, x), _clist(q, x)
    if not qc:
        raise ZeroDivisionError("polynomial division by zero")
    R = _ring_for(pc + qc, mod)
    a, b = _to_ring(R, pc), _to_ring(R, qc)
    quo, rem = _divmod(R, a, b)
    return _from_ring(R, quo, x), _from_ring(R, rem, x)


def polynomial_quotient(p, q, x, *, modulus=None) -> Expr:
    """The quotient of the polynomial division of p by q in x (see ``polynomial_quotient_remainder``).

    >>> x, y = symbols("x y")
    >>> polynomial_quotient(x**3 + 2*x + 1, x**2 - 1, x)
    x
    """
    return polynomial_quotient_remainder(p, q, x, modulus=modulus)[0]


def polynomial_remainder(p, q, x, *, modulus=None) -> Expr:
    """The remainder of the polynomial division of p by q in x, of degree below that of q.

    >>> x, y = symbols("x y")
    >>> polynomial_remainder(x**3 + 2*x + 1, x**2 - 1, x)
    3 * x + 1
    """
    return polynomial_quotient_remainder(p, q, x, modulus=modulus)[1]


def polynomial_reduce(f, polys, gens, *, order="lex", groebner=False) -> tuple[list[Expr], Expr]:
    """(quotients, remainder) of the division of f by the list ``polys`` in the monomial order ``order``
    ("lex", "deglex" or "degrevlex"; the first generator is the largest):
    f = sum(q_i * polys_i) + r, and no term of r is divisible by a leading term of any polys_i.

    With ``groebner=True`` the divisors are first replaced by their reduced Groebner basis
    (``groebner_basis``, F4), so the remainder is the unique normal form of f modulo the ideal and the
    quotients refer to that basis (they are returned with it as a third item). All symbols of the input
    must be among ``gens`` (rational coefficients), as Mathematica's ``PolynomialReduce[f, polys, gens]``.

    >>> x, y = symbols("x y")
    >>> polynomial_reduce(x**2*y + x*y**2 + y**2, [x*y - 1, y**2 - 1], [x, y])
    ([x + y, 1], x + y + 1)
    """
    gens = [_var(g) for g in gens]
    f = _as_expr(f)
    polys = [_as_expr(g, f.context) for g in polys]
    extra = set().union(*[free_symbols(e) for e in [f] + polys]) - set(gens)
    if extra:
        raise UnsupportedDomainError("polynomial_reduce: every symbol must be in gens, not " +
                                     ", ".join(sorted(str(s) for s in extra)))
    if order not in ("lex", "deglex", "degrevlex"):
        raise ValueError("order must be 'lex', 'deglex' or 'degrevlex'")
    if groebner:
        from .algebra import groebner_basis
        basis = groebner_basis(polys, gens, order=order)
        qs, r = _core.polynomial_reduce(f, list(basis), gens, order)
        return list(qs), r, list(basis)
    qs, r = _core.polynomial_reduce(f, polys, gens, order)
    return list(qs), r


# ---------------------------------------------------------------- gcd and lcm

def polynomial_gcd(f, g, *more, modulus=None) -> Expr:
    """The monic greatest common divisor of polynomials over Q (multivariate), or over F_p with
    ``modulus=p`` (``gcd_poly``; it is the monic gcd, the integer content is not kept).

    >>> x, y = symbols("x y")
    >>> polynomial_gcd(x**2*y - y, x*y + y)
    x * y + y
    """
    mod = _check_modulus(modulus)
    out = _as_expr(f)
    for h in (g,) + more:
        out = gcd_poly(out, _as_expr(h, out.context), modulus=mod)
    if len((g,) + more) == 0:
        out = gcd_poly(out, out, modulus=mod)
    return out


def polynomial_lcm(f, g, *more, modulus=None) -> Expr:
    """The monic least common multiple of polynomials over Q (multivariate), or over F_p with ``modulus=p``.

    >>> x, y = symbols("x y")
    >>> polynomial_lcm(x**2 - 1, x**2 + 2*x + 1)
    x^3 + x^2 - x - 1
    """
    mod = _check_modulus(modulus)
    out = _as_expr(f)
    if mod is None:
        try:
            res = out
            for h in (g,) + more:
                res = _core.lcm_poly_q(res, _as_expr(h, out.context))
            return res
        except (UnsupportedDomainError, InternalError):
            pass
    for h in (g,) + more:
        h = _as_expr(h, out.context)
        if _is_zero(out) or _is_zero(h):
            return api.number(0, out.context)
        d = gcd_poly(out, h, modulus=mod)
        prod = api.cancel(out * h / d, modulus=mod) if mod else api.cancel(out * h / d)
        out = gcd_poly(prod, prod, modulus=mod)   # monic normalisation
    return out


def _is_zero(e):
    return e.is_number() and e.to_python() == 0


# ---------------------------------------------------------------- subresultants

def _det(R, M):
    """Determinant over the field R by Gaussian elimination."""
    n = len(M)
    M = [list(r) for r in M]
    det = R.one
    for c in range(n):
        piv = next((r for r in range(c, n) if not R.is_zero(M[r][c])), None)
        if piv is None:
            return R.zero
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            det = R.neg(det)
        det = R.mul(det, M[c][c])
        for r in range(c + 1, n):
            if R.is_zero(M[r][c]):
                continue
            t = R.div(M[r][c], M[c][c])
            for k in range(c, n):
                M[r][k] = R.sub(M[r][k], R.mul(t, M[c][k]))
    return det


def subresultants(f, g, x, *, polynomials=False, modulus=None) -> list[Expr]:
    """The subresultant chain of f and g in x, for j = 0, 1, ..., min(deg f, deg g) - 1.

    Returns the principal subresultant coefficients psc_j (the coefficient of x^j in S_j) as a list
    ``[psc_0, ..., psc_(n-1)]``, n = min(deg f, deg g); ``psc_0`` is ``resultant(f, g, x)``. With
    ``polynomials=True`` the subresultant polynomials S_j themselves are returned. They are the
    determinants of the Sylvester-Habicht submatrices (rows of f first). The degree of S_j is at most j,
    and S_j is a polynomial-remainder-sequence element of f and g up to a factor in the other symbols.

    >>> x, y = symbols("x y")
    >>> subresultants(x**3 + x + 1, x**2 - 2, x)
    [-17, 3]
    """
    x, mod = _var(x), _check_modulus(modulus)
    fc, gc = _clist(f, x), _clist(g, x)
    R = _ring_for(fc + gc, mod)
    a, b = _to_ring(R, fc), _to_ring(R, gc)
    if not a or not b:
        return []
    m, n = len(a) - 1, len(b) - 1     # degrees
    out = []
    for j in range(min(m, n)):
        rows = []
        w = m + n - j      # columns: x^(w-1) ... x^0
        for i in range(n - j - 1, -1, -1):          # x^i f
            row = [R.zero] * w
            for k, c in enumerate(a):
                row[w - 1 - (k + i)] = c
            rows.append(row)
        for i in range(m - j - 1, -1, -1):          # x^i g
            row = [R.zero] * w
            for k, c in enumerate(b):
                row[w - 1 - (k + i)] = c
            rows.append(row)
        top = m + n - 2 * j - 1
        coeffs = []
        for k in range(0 if polynomials else j, j + 1):
            cols = list(range(top)) + [w - 1 - k]
            coeffs.append((k, _det(R, [[r[c] for c in cols] for r in rows])))
        if polynomials:
            out.append(_from_ring(R, [c for _, c in coeffs], x))
        else:
            out.append(R.to_expr(coeffs[0][1]) if R is not _ZP else R.to_expr(coeffs[0][1]))
    return out


# ---------------------------------------------------------------- square-free factorisation

def _factor_parts(e):
    return list(e.args) if e.kind == "mul" else [e]


def factor_square_free(f, *, modulus=None, as_list=False):
    """The square-free factorisation of f over Q (or over F_p with ``modulus=p``): a constant times a
    product of pairwise coprime square-free factors raised to increasing powers, the multiplicities of
    the roots. Multivariate and rational functions are supported (denominator factors get negative
    powers). With ``as_list=True`` the pair (constant, [(factor, multiplicity), ...]) is returned.
    As Mathematica's ``FactorSquareFree``.

    >>> x, y = symbols("x y")
    >>> factor_square_free(x**5 + x**4 - x - 1)
    (x^3 - x^2 + x - 1) * (x + 1)^2
    >>> factor_square_free(x**4 - 2*x**3 + x**2, as_list=True)
    (1, [(x^2 - x, 2)])
    """
    mod = _check_modulus(modulus)
    f = _as_expr(f)
    if mod is None:
        const, fs = _core.factor_square_free_q(f)
        grouped: dict = {}
        for g, k in fs:
            grouped[int(k)] = grouped[int(k)] * g if int(k) in grouped else g
        pairs = [(expand(g) if len([1 for _, kk in fs if int(kk) == k]) > 1 else g, k)
                 for k, g in sorted(grouped.items())]
    else:
        const, pairs = api.number(1, f.context), {}
        full = factor(f, modulus=mod)
        acc: dict = {}
        c = 1
        for t in _factor_parts(full):
            base, ex = (t.args[0], int(t.args[1].to_python())) if t.kind == "pow" else (t, 1)
            if base.is_number():
                c = c * Fraction(base.to_python()) ** ex
            else:
                acc[ex] = acc.get(ex, api.number(1, f.context)) * base
        const = api.number(c, f.context)
        pairs = [(expand(g), k) for k, g in sorted(acc.items())]
    pairs = [(g, k) for g, k in pairs]
    if as_list:
        return const, pairs
    out = const
    for g, k in pairs:
        out = out * g**k
    return out


# ---------------------------------------------------------------- functional decomposition

def _pmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        if u:
            for j, v in enumerate(b):
                out[i + j] += u * v
    return out


def _ppow(a, k):
    r = [Fraction(1)]
    for _ in range(k):
        r = _pmul(r, a)
    return r


def _decompose_step(F, d):
    """F = g(h) with deg h = d (F a Fraction list, low to high, any leading coefficient): (g, h) or None."""
    n = len(F) - 1
    k = n // d
    lc = F[-1]
    mon = [c / lc for c in F]
    h = [Fraction(0)] * (d + 1)
    h[d] = Fraction(1)
    for i in range(1, d + 1):          # the coefficient of x^(d-i) from x^(n-i) of h^k
        pw = _ppow(h, k)
        h[d - i] = (mon[n - i] - pw[n - i]) / k
    shift = h[0]
    h[0] = Fraction(0)                  # h(0) = 0: constants go into g
    coeffs, rest = [], list(F)
    while rest:
        qq, rr = _divmod(_QQ, rest, h)
        if len(rr) > 1:
            return None
        coeffs.append(rr[0] if rr else Fraction(0))
        rest = qq
    return coeffs, h


def decompose(f, x) -> list[Expr]:
    """The complete functional decomposition of a polynomial f over Q: a list [g1, ..., gk] with
    f = g1(g2(...gk(x)...)), outermost first, no gi decomposable, and every gi (except g1) monic with
    zero constant term. A polynomial that does not decompose gives [f]. As Mathematica's ``Decompose``.

    >>> x, y = symbols("x y")
    >>> decompose(x**6 + 3*x**4 + 3*x**2 + 1, x)
    [x^3 + 3 * x^2 + 3 * x + 1, x^2]
    """
    x = _var(x)
    try:
        fe = _as_expr(f)
        if not free_symbols(fe) - {x}:
            return list(_core.decompose_q(fe, x))
    except (UnsupportedDomainError, InternalError):
        pass
    cs = _clist(f, x)
    try:
        F = _to_ring(_QQ, cs)
    except TypeError:
        raise UnsupportedDomainError("decompose: rational coefficients only") from None
    if len(F) <= 1:
        return [_as_expr(f)]
    inner = []
    while True:
        n = len(F) - 1
        found = None
        for d in range(2, n):
            if n % d == 0:
                r = _decompose_step(F, d)
                if r is not None:
                    found = r
                    break
        if found is None:
            break
        F, h = found
        inner.append(h)
    return [_from_ring(_QQ, F, x)] + [_from_ring(_QQ, h, x) for h in reversed(inner)]


# ---------------------------------------------------------------- interpolation

def interpolating_polynomial(data, x) -> Expr:
    """The polynomial of lowest degree through the data, expanded. ``data`` is a list of values (taken
    at x = 1, 2, ..., n) or of pairs (xi, yi) with distinct rational xi; the values may be symbolic.
    As Mathematica's ``InterpolatingPolynomial`` (which returns the Newton form).

    >>> x, y = symbols("x y")
    >>> interpolating_polynomial([1, 4, 9, 16], x)
    x^2
    >>> interpolating_polynomial([(0, 1), (1, 3), (3, 2)], x)
    17 * x / 6 - 5 * x^2 / 6 + 1
    """
    x = _var(x)
    data = list(data)
    if not data:
        raise ValueError("interpolating_polynomial needs at least one data point")
    if all(isinstance(d, (list, tuple)) and len(d) == 2 for d in data):
        xs, ys = [d[0] for d in data], [d[1] for d in data]
    else:
        xs, ys = list(range(1, len(data) + 1)), data
    try:   # rational data: Newton form over fmpq in C++
        return _core.interpolate_q([str(_QQ.conv(v)) for v in xs], [str(_QQ.conv(v)) for v in ys], x)
    except TypeError:
        pass
    R = _ring_for(list(xs) + list(ys))
    try:
        xs = [R.conv(v) for v in xs]
    except TypeError:
        raise UnsupportedDomainError("interpolating_polynomial: the abscissae must be numbers") from None
    ys = [R.conv(v) for v in ys]
    n = len(xs)
    for i in range(n):
        for j in range(i):
            if R.is_zero(R.sub(xs[i], xs[j])):
                raise ValueError("interpolating_polynomial: the abscissae must be distinct")
    dd = list(ys)                       # divided differences, in place
    for lvl in range(1, n):
        for i in range(n - 1, lvl - 1, -1):
            dd[i] = R.div(R.sub(dd[i], dd[i - 1]), R.sub(xs[i], xs[i - lvl]))
    p = [dd[n - 1]]                     # Horner in the Newton basis
    for k in range(n - 2, -1, -1):
        nxt = [R.zero] * (len(p) + 1)
        for i, c in enumerate(p):
            nxt[i + 1] = R.add(nxt[i + 1], c)
            nxt[i] = R.sub(nxt[i], R.mul(c, xs[k]))
        nxt[0] = R.add(nxt[0], dd[k])
        p = nxt
    return _from_ring(R, _trim(R, p), x)


# ---------------------------------------------------------------- real-root isolation

class RootInterval(NamedTuple):
    """An isolated real root: the closed interval [lo, hi] (exact Fractions) and the multiplicity.

    ``lo == hi`` is an exactly known rational root. Otherwise the root is the only one of the polynomial
    in [lo, hi], the endpoints are not roots, and the square-free part changes sign across the interval.
    """
    lo: Fraction
    hi: Fraction
    multiplicity: int

    @property
    def interval(self):
        return (self.lo, self.hi)


def _sgn_at(cs, a):
    """Sign of the integer-coefficient polynomial cs (low to high) at the Fraction a."""
    num, den = a.numerator, a.denominator
    n = len(cs) - 1
    acc = cs[n]
    dp = 1
    for i in range(n - 1, -1, -1):
        dp *= den
        acc = acc * num + cs[i] * dp
    return (acc > 0) - (acc < 0)


def _simplest(lo, hi):
    """The rational of smallest denominator in the interval [lo, hi] (continued fractions)."""
    from math import floor
    if lo > 0 or hi < 0:
        if hi < 0:
            return -_simplest(-hi, -lo)
        fl = floor(lo)
        if Fraction(fl) == lo:
            return lo
        if fl + 1 <= hi:
            return Fraction(fl + 1)
        return fl + 1 / _simplest(1 / (hi - fl), 1 / (lo - fl))
    return Fraction(0)


def _as_fraction(w, what="width"):
    if isinstance(w, Expr):
        if not w.is_number():
            raise TypeError(f"{what} must be a positive rational number")
        w = w.to_python()
    w = Fraction(w)
    if w <= 0:
        raise ValueError(f"{what} must be positive")
    return w


def _int_coeffs(g, x):
    from math import lcm
    cs = _to_ring(_QQ, _clist(g, x))
    den = lcm(*[c.denominator for c in cs]) if cs else 1
    return [int(c * den) for c in cs]


def root_intervals(p, x, *, width=None) -> list[RootInterval]:
    """Exact isolation of the real roots of a univariate polynomial with rational coefficients.

    Returns one ``RootInterval(lo, hi, multiplicity)`` per distinct real root, in increasing order,
    with exact Fraction endpoints. The intervals are pairwise disjoint (``hi_i < lo_(i+1)``). A rational
    root found exactly has ``lo == hi``; otherwise the interval is closed, its endpoints are not roots,
    it contains exactly one root, and the square-free factor of p vanishing there changes sign across
    it (so a sign chart of p can be built from the endpoints' signs and the multiplicities).
    ``width`` (a positive rational) bisects every non-degenerate interval until hi - lo <= width.

    The polynomial is first split into its square-free factors (``factor_square_free``), whose roots
    are isolated by FLINT's certified ``arb_fmpz_poly_complex_roots`` (balls, then exact rational
    endpoints); the signs at the endpoints are verified in exact integer arithmetic, and intervals of
    roots of different factors are bisected until disjoint. A constant has no roots: ``[]``.

    >>> x, y = symbols("x y")
    >>> [(r.lo, r.hi, r.multiplicity) for r in root_intervals((x - 1)*(x + 2)**2, x)]
    [(Fraction(-2, 1), Fraction(-2, 1), 2), (Fraction(1, 1), Fraction(1, 1), 1)]
    """
    x = _var(x)
    p = _as_expr(p)
    extra = free_symbols(p) - {x}
    if extra:
        raise UnsupportedDomainError("root_intervals: p must be a polynomial in " + str(x) +
                                     " with rational coefficients, not in " + ", ".join(sorted(map(str, extra))))
    w = None if width is None else _as_fraction(width)
    try:    # the whole algorithm in C++ (FLINT square-free factorisation, VCA isolation, exact endpoints)
        return [RootInterval(Fraction(lo), Fraction(hi), int(m))
                for lo, hi, m in _core.root_intervals_q(p, x, "" if w is None else str(w))]
    except (UnsupportedDomainError, InternalError):
        pass
    cs = _clist(p, x)
    if not cs:
        raise ValueError("root_intervals: the zero polynomial has every number as a root")
    try:
        _to_ring(_QQ, cs)
    except TypeError:
        raise UnsupportedDomainError("root_intervals: rational coefficients only") from None
    if len(cs) == 1:
        return []
    const, fs = _core.factor_square_free_q(p)
    items = []     # [lo, hi, multiplicity, integer coefficients of the owning factor]
    for g, k in fs:
        if int(k) < 0:
            continue
        ic = _int_coeffs(g, x)
        if len(ic) < 2:
            continue
        for slo, shi in _core.real_root_intervals([str(c) for c in ic]):
            lo, hi = Fraction(slo), Fraction(shi)
            a, b = _sgn_at(ic, lo), _sgn_at(ic, hi)
            if a == 0:
                items.append([lo, lo, int(k), ic])
            elif b == 0:
                items.append([hi, hi, int(k), ic])
            elif a * b < 0:
                t = [lo, hi, int(k), ic]
                q2 = ic[-1] * ic[-1]           # a rational root p/q has q | leading coefficient
                while t[1] - t[0] >= Fraction(1, q2) and t[0] != t[1]:
                    _bisect(t)
                if t[0] != t[1]:
                    s = _simplest(t[0], t[1])  # then the simplest rational of the interval is the only candidate
                    if _sgn_at(ic, s) == 0:
                        t[0] = t[1] = s
                items.append(t)
            else:                                   # cannot happen for an isolating interval
                raise RuntimeError("root_intervals: an isolating interval lost its sign change")
    items.sort(key=lambda t: (t[0], t[1]))
    while True:
        bad = [i for i in range(len(items) - 1) if items[i][1] >= items[i + 1][0]]
        if not bad:
            break
        for i in bad:
            for t in (items[i], items[i + 1]):
                _bisect(t)
        items.sort(key=lambda t: (t[0], t[1]))
    _coarsen(items)
    if w is not None:
        for t in items:
            while t[1] - t[0] > w:
                _bisect(t)
    return [RootInterval(t[0], t[1], t[2]) for t in items]


def _coarsen(items):
    """Widens the isolating intervals to simple rational endpoints without leaving the gaps between roots
    (the endpoints are the simplest rationals in the gaps, as Mathematica's RootIntervals does): sign charts
    are built on small numbers instead of 20-digit dyadics. Rational roots stay points."""
    tiny = [(t[0], t[1]) for t in items]
    for i, t in enumerate(items):
        a, b = tiny[i]
        if a == b:
            continue
        lo = _simplest_open(a - 1, a) if i == 0 else _simplest_open((tiny[i - 1][1] + a) / 2, a)
        hi = _simplest_open(b, b + 1) if i == len(items) - 1 else _simplest_open(b, (b + tiny[i + 1][0]) / 2)
        ic = t[3]
        if _sgn_at(ic, lo) * _sgn_at(ic, hi) < 0:        # always true: only this root lies in [lo, hi]
            t[0], t[1] = lo, hi


def _simplest_open(a, b):
    """The rational of smallest denominator in the open interval (a, b), a < b."""
    from math import floor
    fl = floor(a)
    if fl + 1 < b:
        return Fraction(fl + 1)
    if a == fl:                      # (fl, b) with b <= fl + 1: fl + 1/q, the smallest q with 1/q < b - fl
        return fl + Fraction(1, floor(1 / (b - fl)) + 1)
    return fl + 1 / _simplest_open(1 / (b - fl), 1 / (a - fl))


def _bisect(t):
    """Halves the isolating interval t = [lo, hi, m, coefficients] in place (a rational root becomes a point)."""
    lo, hi, _, ic = t
    if lo == hi:
        return
    mid = (lo + hi) / 2
    s = _sgn_at(ic, mid)
    if s == 0:
        t[0] = t[1] = mid
    elif s == _sgn_at(ic, lo):
        t[0] = mid
    else:
        t[1] = mid


# ---------------------------------------------------------------- script (.ws) names

SCRIPT_VARIABLE_POSITIONS = {"resultant": (2,), "discriminant": (1,), "subresultants": (2,), "polynomialQuotient": (2,),
                             "polynomialRemainder": (2,), "polynomialQuotientRemainder": (2,), "polynomialReduce": (2,),
                             "decompose": (1,), "interpolatingPolynomial": (1,), "rootIntervals": (1,)}


def script_builtins() -> dict:
    """The camelCase names of this module for .ws scripts (registered in ``script.BUILTINS``). Options are
    trailing rules: ``polynomialGCD(f, g, modulus -> 7)``, ``rootIntervals(p, x, width -> 1/100)``."""
    def split(args):
        pos, kw = [], {}
        for a in args:
            if type(a).__name__ == "Rule":
                kw[str(a[0])] = a[1]
            else:
                pos.append(a)
        return pos, kw

    def num(v):
        return api.number(v) if isinstance(v, (int, Fraction)) and not isinstance(v, bool) else v

    def opt_int(kw, name):
        v = kw.pop(name, None)
        return None if v is None else int(v.to_python() if isinstance(v, Expr) else v)

    def with_opts(fn, allowed):
        def call(*args):
            pos, kw = split(args)
            bad = set(kw) - set(allowed)
            if bad:
                raise TypeError(f"unknown option {sorted(bad)[0]} (options: {', '.join(allowed) or 'none'})")
            opts = {}
            for k, v in kw.items():
                opts[k] = int(v.to_python()) if k == "modulus" else (v if k != "order" else str(v).strip('"'))
            return fn(*pos, **opts)
        return call

    def interval(r):
        return [[num(r.lo), num(r.hi)], num(r.multiplicity)]

    def sqf(f, *rest):
        pos, kw = split((f,) + rest)
        mod = opt_int(kw, "modulus")
        c, fs = factor_square_free(pos[0], modulus=mod, as_list=True)
        return [c, [[g, num(k)] for g, k in fs]] if kw.get("list") else factor_square_free(pos[0], modulus=mod)

    return {
        "resultant": lambda f, g, x: resultant(f, g, x),
        "discriminant": lambda f, x: discriminant(f, x),
        "subresultants": with_opts(lambda f, g, x, polynomials=None, modulus=None: subresultants(
            f, g, x, polynomials=bool(polynomials), modulus=modulus), ("modulus", "polynomials")),
        "polynomialGCD": with_opts(polynomial_gcd, ("modulus",)),
        "polynomialLCM": with_opts(polynomial_lcm, ("modulus",)),
        "polynomialQuotient": with_opts(polynomial_quotient, ("modulus",)),
        "polynomialRemainder": with_opts(polynomial_remainder, ("modulus",)),
        "polynomialQuotientRemainder": with_opts(lambda *a, **k: list(polynomial_quotient_remainder(*a, **k)), ("modulus",)),
        "polynomialReduce": with_opts(lambda f, ps, xs, order="lex", groebner=None: _reduce_out(
            polynomial_reduce(f, ps, xs, order=order, groebner=bool(groebner))), ("order", "groebner")),
        "factorSquareFree": sqf,
        "decompose": lambda f, x: decompose(f, x),
        "interpolatingPolynomial": lambda data, x: interpolating_polynomial(_data(data), x),
        "rootIntervals": with_opts(lambda p, x, width=None: [interval(r) for r in root_intervals(p, x, width=width)],
                                   ("width",)),
    }


def _reduce_out(r):
    return [list(r[0]), r[1]] + ([list(r[2])] if len(r) > 2 else [])


def _data(d):
    return [tuple(v) if isinstance(v, list) else v for v in d]
