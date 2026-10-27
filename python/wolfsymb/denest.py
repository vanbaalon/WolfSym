"""Denesting of radicals and rationalisation of denominators (core plan C1b-lite, used by ``simplify``).

Exact arithmetic in ``Q(radicals, i)``
--------------------------------------
Numeric algebraic expressions built from rationals, ``I``, sums, products, integer powers and rational powers of
positive rationals are written over a power basis. An element is a dict from monomials to rational coefficients;
a monomial is ``prod p^f`` over primes ``p`` with ``0 < f < 1`` times ``i^0`` or ``i^1``. Distinct such monomials
over a common denominator of the exponents are linearly independent over Q (Besicovitch), so the representation is
canonical, equality is dict equality and inversion is linear algebra over Q on the power basis.

``rationalize_denominator(expr)``
    The canonical form ``(c0 + c1 m1 + ...) / D`` with an integer ``D``: ``1/(1+sqrt(2)) -> sqrt(2) - 1``,
    ``1/(sqrt(2)+sqrt(3)+sqrt(5))``, ``1/(1+2^(1/3))``, ``1/(1+I sqrt(3)) -> (1 - I sqrt(3))/4``. Numeric
    subexpressions are normalised whole (so ``1/(sqrt(2)-1) + 1/(sqrt(2)+1) -> 2 sqrt(2)``). Symbolic radical
    denominators (``1/(sqrt(x)+sqrt(y))``, ``1/(a+sqrt(b))``) are conjugated only with ``symbolic=True``; the
    conjugated denominator can vanish where the original did not, so ``report=True`` lists ``den != 0``.

``denest(expr)``
    ``sqrt(a + b sqrt(c))`` with ``a^2 - b^2 c`` a square in the base field (any number of nested square-root
    levels over Q, so ``sqrt(5+2 sqrt(6)) = sqrt(2)+sqrt(3)`` and ``sqrt(8+2sqrt(10)+2sqrt(15)+2sqrt(6)) =
    sqrt(2)+sqrt(3)+sqrt(5)``), and ``(a + b sqrt(c))^(1/3)`` by the Cardano criterion. A denested form is kept
    only when it has fewer leaves and is proved equal: squared or cubed exactly in the field, the principal
    branch fixed by a 60-digit decimal evaluation, and the final value compared exactly with FLINT ``qqbar`` when
    :mod:`wolfsymb.algebraic` is available.

Roots of order 3 to 6 of a numeric radical that stay in the field of its radicals (``(17+12 sqrt(2))^(1/4) =
1 + sqrt(2)``, Ramanujan's ``(2^(1/3) - 1)^(1/3)``) are found by an integer-relation search and proved by powering
in the field (``larger=True`` keeps a result with more leaves when the nesting depth drops).

**Algorithms and credits.** Square roots: Borodin, Fagin, Hopcroft, Tompa, *Decreasing the nesting depth of
expressions involving square roots* (JSC 1985); Zippel, *Simplification of expressions involving radicals* (JSC
1985); Landau, *Simplification of nested radicals* (SIAM J. Comput. 1992) and *How to tangle with a nested radical*
(Math. Intelligencer 1994). Exact comparison of sums of radicals: cf. Blomer (FOCS 1991); here by the canonical power
basis and FLINT qqbar. Integer relations: Ferguson and Bailey's PSLQ (1992) through mpmath.
"""

from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
from math import gcd

from . import _core, api
from .errors import UnsupportedDomainError

__all__ = ["denest", "rationalize_denominator", "simplify_pass", "has_radicals", "SCRIPT_FUNCTIONS"]

_MAX_DIM = 96            # largest power basis used for an inversion
_MAX_BITS = 180          # largest radicand factored


# ------------------------------------------------------------------------------------------ the field

def _factor(n: int) -> dict:
    """{prime: exponent} of a positive integer."""
    if n == 1:
        return {}
    if n.bit_length() > _MAX_BITS:
        raise UnsupportedDomainError("radicand too large to factor")
    return {int(p): int(e) for p, e in _core.nt_factor(str(n))}


_ZERO = ((), 0)
_ONE = ((), 0)


def _mono_mul(m1, m2):
    """(coefficient, monomial) of the product of two monomials."""
    d = dict(m1[0])
    c = Fraction(1)
    for p, f in m2[0]:
        g = d.get(p, Fraction(0)) + f
        if g >= 1:
            g -= 1
            c *= p
        if g == 0:
            d.pop(p, None)
        else:
            d[p] = g
    i = m1[1] + m2[1]
    if i == 2:
        i = 0
        c = -c
    return c, (tuple(sorted(d.items())), i)


class Elt:
    """An element of Q(radicals, i): ``t`` maps monomials to nonzero Fractions."""

    __slots__ = ("t",)

    def __init__(self, t=None):
        self.t = {m: c for m, c in (t or {}).items() if c != 0}

    @staticmethod
    def const(c):
        return Elt({_ONE: Fraction(c)})

    def is_zero(self):
        return not self.t

    def is_rational(self):
        return all(m == _ONE for m in self.t)

    def rational(self) -> Fraction:
        return self.t.get(_ONE, Fraction(0))

    def has_i(self):
        return any(m[1] for m in self.t)

    def __add__(self, o):
        t = dict(self.t)
        for m, c in o.t.items():
            t[m] = t.get(m, 0) + c
        return Elt(t)

    def __neg__(self):
        return Elt({m: -c for m, c in self.t.items()})

    def __sub__(self, o):
        return self + (-o)

    def __mul__(self, o):
        t = {}
        for m1, c1 in self.t.items():
            for m2, c2 in o.t.items():
                c, m = _mono_mul(m1, m2)
                t[m] = t.get(m, 0) + c * c1 * c2
        return Elt(t)

    def scale(self, c):
        return Elt({m: v * c for m, v in self.t.items()})

    def __eq__(self, o):
        return self.t == o.t

    def __hash__(self):
        return hash(frozenset(self.t.items()))

    def power(self, n: int):
        if n < 0:
            r = self.inverse()
            return None if r is None else r.power(-n)
        out, b = Elt.const(1), self
        while n:
            if n & 1:
                out = out * b
            b = b * b
            n >>= 1
        return out

    def primes(self):
        s = set()
        for m in self.t:
            for p, _ in m[0]:
                s.add(p)
        return s

    def inverse(self):
        """The inverse by linear algebra on the power basis, or None (zero, or basis too large)."""
        if self.is_zero():
            return None
        if self.is_rational():
            return Elt.const(1 / self.rational())
        N, ib = {}, False
        for m in self.t:
            ib = ib or bool(m[1])
            for p, f in m[0]:
                N[p] = N.get(p, 1) * f.denominator // gcd(N.get(p, 1), f.denominator)
        primes = sorted(N)
        dim = 2 if ib else 1
        for p in primes:
            dim *= N[p]
        if dim > _MAX_DIM:
            return None
        # build the basis explicitly
        monos = [({}, 0)]
        for p in primes:
            monos = [({**d, **({p: Fraction(e, N[p])} if e else {})}, i) for d, i in monos for e in range(N[p])]
        if ib:
            monos = [(d, j) for d, i in monos for j in (0, 1)]
        basis = [(tuple(sorted(d.items())), i) for d, i in monos]
        index = {b: k for k, b in enumerate(basis)}
        # column j = self * basis[j]
        rows = [[Fraction(0)] * (dim + 1) for _ in range(dim)]
        for j, b in enumerate(basis):
            prod = self * Elt({b: Fraction(1)})
            for m, c in prod.t.items():
                rows[index[m]][j] = c
        rows[index[_ONE]][dim] = Fraction(1)
        # Gaussian elimination
        r = 0
        for col in range(dim):
            piv = next((k for k in range(r, dim) if rows[k][col] != 0), None)
            if piv is None:
                return None
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = 1 / rows[r][col]
            rows[r] = [v * inv for v in rows[r]]
            for k in range(dim):
                if k != r and rows[k][col] != 0:
                    f = rows[k][col]
                    rows[k] = [a - f * b for a, b in zip(rows[k], rows[r])]
            r += 1
        return Elt({basis[k]: rows[k][dim] for k in range(dim) if rows[k][dim] != 0})


# ------------------------------------------------------------------------------------------ conversion

def _frac(e):
    return Fraction(e.to_python())


def _number_elt(e):
    try:
        return Elt.const(_frac(e))
    except (TypeError, ValueError):
        pass
    try:
        re_, im_ = _frac(api.re(e)), _frac(api.im(e))
    except (TypeError, ValueError):
        return None
    return Elt({_ONE: re_, ((), 1): im_})


def _rational_power(r: Fraction, ex: Fraction):
    """r^ex for a positive rational r as an Elt."""
    primes = _factor(r.numerator)
    for p, v in _factor(r.denominator).items():
        primes[p] = primes.get(p, 0) - v
    coef, mono = Fraction(1), {}
    for p, v in primes.items():
        t = ex * v
        k = t.numerator // t.denominator
        f = t - k
        coef *= Fraction(p) ** k
        if f:
            mono[p] = f
    return Elt({(tuple(sorted(mono.items())), 0): coef})


def from_expr(e, memo=None):
    """The Elt of a numeric algebraic expression, or None (symbols, functions, unsupported powers)."""
    if memo is None:
        memo = {}
    if e in memo:
        return memo[e]
    k = e.kind
    out = None
    try:
        if k == "number":
            out = _number_elt(e)
        elif k in ("add", "mul"):
            out = Elt() if k == "add" else Elt.const(1)
            for a in e.args:
                v = from_expr(a, memo)
                if v is None:
                    out = None
                    break
                out = out + v if k == "add" else out * v
        elif k == "pow":
            base, ex = e.args
            if ex.kind == "number":
                try:
                    q = _frac(ex)
                except (TypeError, ValueError):
                    q = None
                b = from_expr(base, memo) if q is not None else None
                if b is not None and q is not None:
                    if q.denominator == 1:
                        out = b.power(int(q))
                    elif b.is_rational():
                        r = b.rational()
                        if r > 0:
                            out = _rational_power(r, q)
                        elif r < 0 and q.denominator == 2:
                            s = _rational_power(-r, Fraction(1, 2)) * Elt({((), 1): Fraction(1)})
                            out = s.power(int(q * 2))
    except UnsupportedDomainError:
        out = None
    memo[e] = out
    return out


def _mono_expr(mono, ctx=None):
    groups = {}
    for p, f in mono[0]:
        groups.setdefault(f, 1)
        groups[f] *= p
    parts = []
    for f in sorted(groups):
        parts.append(api.number(groups[f], ctx) ** api.rational(f.numerator, f.denominator, ctx))
    if mono[1]:
        parts.append(api.I)
    return parts


def to_expr(x: Elt, ctx=None):
    """``(sum c_m m) / D`` with integer D and coprime integer coefficients."""
    if x.is_zero():
        return api.number(0, ctx)
    D = 1
    for c in x.t.values():
        D = D * c.denominator // gcd(D, c.denominator)
    ints = {m: int(c * D) for m, c in x.t.items()}
    g = D
    for v in ints.values():
        g = gcd(g, abs(v))
    D //= g
    terms = []
    for m in sorted(ints, key=lambda m: (len(m[0]), m)):
        c = ints[m] // g
        factors = ([api.number(c, ctx)] if c != 1 or (not m[0] and not m[1]) else []) + _mono_expr(m, ctx)
        terms.append(api.mul(*factors) if len(factors) > 1 else factors[0])
    s = api.add(*terms) if len(terms) > 1 else terms[0]
    return s if D == 1 else api.rational(1, D, ctx) * s


# ------------------------------------------------------------------------------------------ numerics

_PREC = 70
_DEC = {}


def _dec(x: Elt) -> Decimal:
    """A 70-digit decimal value of a real element (no i)."""
    with localcontext() as ctx:
        ctx.prec = _PREC
        total = Decimal(0)
        for m, c in x.t.items():
            v = Decimal(c.numerator) / Decimal(c.denominator)
            for p, f in m[0]:
                key = (p, f)
                if key not in _DEC:
                    _DEC[key] = Decimal(p) ** (Decimal(f.numerator) / Decimal(f.denominator))
                v *= _DEC[key]
            total += v
        return total


def _sign(x: Elt):
    """-1, 0, 1 for a real nonzero element (None when too close to zero to decide)."""
    if x.is_zero():
        return 0
    v = _dec(x)
    if abs(v) < Decimal(10) ** -45:
        return None
    return 1 if v > 0 else -1


# ------------------------------------------------------------------------------------------ square roots

def _isqrt_frac(r: Fraction):
    if r < 0:
        return None
    from math import isqrt
    a, b = isqrt(r.numerator), isqrt(r.denominator)
    return Fraction(a, b) if a * a == r.numerator and b * b == r.denominator else None


def _split(x: Elt, p: int):
    """(a, b) with x = a + b sqrt(p), a and b free of p; None when p occurs with another exponent."""
    a, b = {}, {}
    half = Fraction(1, 2)
    for m, c in x.t.items():
        d = dict(m[0])
        f = d.pop(p, Fraction(0))
        key = (tuple(sorted(d.items())), m[1])
        if f == 0:
            a[key] = c
        elif f == half:
            b[key] = c
        else:
            return None
    return Elt(a), Elt(b)


def _multiquadratic(x: Elt) -> bool:
    return not x.has_i() and all(f == Fraction(1, 2) for m in x.t for _, f in m[0])


def sqrt_in_field(x: Elt, depth=0):
    """An element g of the field of x (multiquadratic, real) with g^2 = x, or None."""
    if x.is_zero():
        return Elt()
    if not _multiquadratic(x) or depth > 8:
        return None
    if x.is_rational():
        r = _isqrt_frac(x.rational())
        return None if r is None else Elt.const(r)
    p = max(x.primes())
    a, b = _split(x, p)
    delta = sqrt_in_field(a * a - b * b.scale(p), depth + 1)
    if delta is None:
        return None
    sp = Elt({((( p, Fraction(1, 2)),), 0): Fraction(1)})
    for sgn in (1, -1):
        g2 = (a + delta.scale(sgn)).scale(Fraction(1, 2))
        g = sqrt_in_field(g2, depth + 1)
        if g is None or g.is_zero():
            continue
        gi = g.inverse()
        if gi is None:
            continue
        h = b * gi.scale(Fraction(1, 2))
        cand = g + h * sp
        if cand * cand == x:
            return cand
    return None


def _positive(x: Elt):
    """x with its sign fixed to be positive when x is the square of the returned value."""
    return x if _sign(x) == 1 else -x


def _sqrt_expr(x: Elt, depth=0, ctx=None):
    """An expression of the principal square root of a positive real element."""
    if x.is_rational():
        return to_expr(_rational_power(x.rational(), Fraction(1, 2)), ctx)
    g = sqrt_in_field(x)
    if g is not None:
        return to_expr(_positive(g), ctx)
    if depth < 4:
        d = _denest_sqrt(x, depth + 1, ctx)
        if d is not None:
            return d
    return to_expr(x, ctx) ** api.rational(1, 2, ctx)


def _denest_sqrt(x: Elt, depth=0, ctx=None):
    """sqrt(x) of a positive real multiquadratic element as an expression, or None."""
    if not _multiquadratic(x) or x.is_rational():
        return None
    g = sqrt_in_field(x)
    if g is not None:
        return to_expr(_positive(g), ctx)
    best = None
    for p in sorted(x.primes()):
        a, b = _split(x, p)
        if b.is_zero():
            continue
        delta = sqrt_in_field(a * a - b * b.scale(p))
        if delta is None:
            continue
        delta = _positive(delta) if not delta.is_zero() else delta
        u = (a + delta).scale(Fraction(1, 2))
        v = (a - delta).scale(Fraction(1, 2))
        if _sign(u) != 1 or _sign(v) != 1:
            continue
        su, sv = _sqrt_expr(u, depth, ctx), _sqrt_expr(v, depth, ctx)
        with localcontext() as dctx:
            dctx.prec = _PREC
            target = _dec(x).sqrt()
            ru, rv = _dec(u).sqrt(), _dec(v).sqrt()
            ok = [abs((ru + rv) - target) < Decimal(10) ** -50, abs((ru - rv) - target) < Decimal(10) ** -50]
        for expr, good in ((su + sv, ok[0]), (su - sv, ok[1])):
            if good and (best is None or api.leaf_count(expr) < api.leaf_count(best)):
                best = expr
    return best


def _real_cube_roots(a, b):
    """Real roots of 4x^3 - 3 n x - a (a, n floats), by Newton from a few starts."""
    out = []
    for x0 in (-3.0, -1.0, -0.3, 0.0, 0.3, 1.0, 3.0, 10.0):
        x = x0
        for _ in range(80):
            f = 4 * x ** 3 - 3 * b * x - a
            d = 12 * x * x - 3 * b
            if d == 0:
                break
            x -= f / d
        out.append(x)
    return out


def _denest_cbrt(x: Elt, ctx=None):
    """The real cube root of a positive a + b sqrt(c) (rational a, b; squarefree c) as an expression, or None."""
    if x.has_i() or len(x.t) != 2 or _ONE not in x.t:
        return None
    (m,) = [k for k in x.t if k != _ONE]
    if any(f != Fraction(1, 2) for _, f in m[0]):
        return None
    a, b = x.t[_ONE], x.t[m]
    c = 1
    for p, _ in m[0]:
        c *= p
    N = a * a - b * b * c
    if N == 0:
        return None
    # n^3 = N with n rational
    num, den = _icbrt(abs(N.numerator)), _icbrt(N.denominator)
    if num is None or den is None:
        return None
    n = Fraction(num, den) * (1 if N > 0 else -1)
    s = Elt({m: Fraction(1)})
    for x0 in _real_cube_roots(float(a), float(n)):
        xr = Fraction(x0).limit_denominator(10 ** 6)
        for xc in {xr}:
            den4 = 4 * xc * xc - n
            if den4 == 0:
                continue
            y = b / den4
            g = Elt.const(xc) + s.scale(y)
            if g * g * g == x and _sign(g) == 1:
                return to_expr(g, ctx)
    return None


_NEG: dict = {}          # (element key, k, tier) -> True: a search that found nothing (bounded)
_NEG_MAX = 4096
_CHEAP_BASIS = 12        # largest PSLQ basis in the cheap tier used by simplify (about 10 ms)
_FULL_BASIS = 40


def _denest_root_relation(x: Elt, k: int, ctx=None, deadline=None):
    """Cheap tier (``deadline is None``, used by simplify): the field of x, basis of at most 12 monomials.
    Full tier (explicit ``denest``): also the field extended by the prime factors of k (Ramanujan's 3^(1/3)),
    bases up to 40, until the deadline (``time.monotonic`` value)."""
    import time
    key = (frozenset(x.t.items()), k)
    tiers = (False,) if deadline is None else (False, True)
    for widen in tiers:
        nk = key + (widen, deadline is None)
        if nk in _NEG:
            continue
        if deadline is not None and time.monotonic() > deadline:
            return None
        r = _relation(x, k, ctx, widen, _CHEAP_BASIS if deadline is None else _FULL_BASIS)
        if r is not None:
            return r
        if len(_NEG) >= _NEG_MAX:
            _NEG.clear()
        _NEG[nk] = True
    return None


def _relation(x: Elt, k: int, ctx, widen: bool, cap: int = _FULL_BASIS):
    """The real k-th root of a positive element x as an element of the same radical field, found by an integer
    relation between the numeric root and the power-basis monomials (Ferguson-Bailey PSLQ, 1992, via mpmath) and
    then proved by raising the candidate to the k-th power exactly in the field. This gives Ramanujan's identities
    such as ``(2^(1/3) - 1)^(1/3) = (1 - 2*2^(1/3) + 4*2^(2/3)) / 9 ... `` (a combination of 2^(j/3)) and the
    higher roots whose result stays in the field of x (Landau, Simplification of nested radicals, 1992, treats
    the existence question; the field is the one generated by the radicals of x)."""
    if x.has_i() or x.is_rational():
        return None
    from math import lcm
    primes = sorted({p for m in x.t for p, _ in m[0]})
    L = 1
    for m in x.t:
        for _, f in m[0]:
            L = lcm(L, f.denominator)
    if L == 1:
        L = k if k in (2, 3, 4, 5, 6) else 1
    extra = [p for p in (2, 3, 5) if widen and k % p == 0 and p not in primes]   # Ramanujan: 3^(1/3) for k = 3
    primes = sorted(set(primes) | set(extra))
    if L ** len(primes) > cap or (widen and not extra):
        return None
    import itertools
    import mpmath
    basis = []
    for exps in itertools.product(range(L), repeat=len(primes)):
        mono = (tuple((p, Fraction(e, L)) for p, e in zip(primes, exps) if e), 0)
        basis.append(mono)
    with localcontext() as dctx:
        dctx.prec = _PREC
        target = _dec(x) ** (Decimal(1) / Decimal(k))
        vals = [_dec(Elt({mn: Fraction(1)})) for mn in basis]
    cheap = cap <= _CHEAP_BASIS
    mpmath.mp.dps = 30 if cheap else 60
    rel = mpmath.pslq([mpmath.mpf(str(target))] + [mpmath.mpf(str(v)) for v in vals], maxcoeff=(10 ** 3 if cheap else 10 ** 6), maxsteps=(500 if cheap else 20000))
    if not rel or rel[0] == 0:
        return None
    g = Elt({mn: Fraction(-c, rel[0]) for mn, c in zip(basis, rel[1:]) if c})
    if g.power(k) != x or _sign(g) != 1:
        return None
    return to_expr(g, ctx)


def _icbrt(n: int):
    r = round(n ** (1 / 3)) if n < 10 ** 30 else None
    if r is None:
        lo, hi = 0, 1 << (n.bit_length() // 3 + 2)
        while lo < hi:
            mid = (lo + hi) // 2
            if mid ** 3 < n:
                lo = mid + 1
            else:
                hi = mid
        r = lo
    for c in (r - 1, r, r + 1):
        if c >= 0 and c ** 3 == n:
            return c
    return None


# ------------------------------------------------------------------------------------------ expressions

def _exact_equal(new, old) -> bool:
    """Exact check with qqbar when the algebraic module is present (True when it cannot decide)."""
    try:
        from .algebraic import to_algnum
        return bool(to_algnum(new).equals(to_algnum(old)))
    except (UnsupportedDomainError, ImportError, AttributeError, TypeError, ValueError, RuntimeError):
        return True


def _denest_node(node, base_elt, q: int, p: int, ctx, larger: bool = False, deadline=None):
    """Replacement for base^(p/q), q in (2, 3), or None."""
    if base_elt.has_i() or base_elt.is_rational():
        return None
    s = _sign(base_elt)
    if s is None or s == 0:
        return None
    if q == 2:
        if s == 1:
            g = _denest_sqrt(base_elt, 0, ctx)
        else:
            inner = _denest_sqrt(-base_elt, 0, ctx)
            g = None if inner is None else api.I * inner
    elif q == 3 and s == 1:
        g = _denest_cbrt(base_elt, ctx)
        if g is None:
            g = _denest_root_relation(base_elt, 3, ctx, deadline)
    elif q == 3:
        inner = _denest_root_relation(-base_elt, 3, ctx, deadline)
        g = None if inner is None else -inner
    elif 4 <= q <= 6 and s == 1:
        g = _denest_root_relation(base_elt, q, ctx, deadline)
    else:
        return None
    if g is None:
        return None
    new = g ** api.number(p, ctx) if p != 1 else g
    if not larger and api.leaf_count(new) > api.leaf_count(node):   # equal size is kept: the nesting depth drops
        return None
    if not _exact_equal(new, node):
        return None
    return new


def has_radicals(e) -> bool:
    """True when e has a power with a non-integer rational exponent (cheap pre-check)."""
    stack, seen = [e], set()
    while stack:
        x = stack.pop()
        if x in seen:
            continue
        seen.add(x)
        k = x.kind
        if k == "pow":
            ex = x.args[1]
            if ex.kind == "number":
                try:
                    if _frac(ex).denominator != 1:
                        return True
                except (TypeError, ValueError):
                    pass
        if k in ("add", "mul", "pow", "call"):
            stack.extend(x.args)
    return False


def denest(expr, larger: bool = False, seconds: float = 3.0, cheap: bool = False):
    """``expr`` with each nested square or cube root of a numeric algebraic number replaced by its denested form
    when that is proved equal and has fewer leaves (or, with ``larger=True``, whenever the nesting depth drops,
    even if the result has more leaves: ``(2^(1/3) - 1)^(1/3)`` becomes Ramanujan's three-term sum).
    Roots of order 3 to 6 are searched with an integer-relation search; an explicit call spends at most
    ``seconds`` (default 3) on it and also tries the field widened by the prime factors of the order, while
    ``cheap=True`` (what ``simplify`` uses) searches only bases of at most 12 monomials, about 10 ms per radical.
    Failed searches are remembered per radicand.

    >>> from wolfsymb import parse
    >>> denest(parse("sqrt(3 + 2*sqrt(2))"))
    sqrt(2) + 1
    """
    e = api._as_expr(expr)
    if not has_radicals(e):
        return e
    import time
    deadline = None if cheap else time.monotonic() + seconds
    memo, fmemo = {}, {}

    def go(x):
        if x in memo:
            return memo[x]
        out = x
        if x.kind in ("add", "mul", "pow", "call") and x.args:
            args = [go(a) for a in x.args]
            if any(a is not b for a, b in zip(args, x.args)):
                out = api.rebuild(x, args)
            if out.kind == "pow" and out.args[1].kind == "number":
                try:
                    q = _frac(out.args[1])
                except (TypeError, ValueError):
                    q = None
                if q is not None and q.denominator in (2, 3, 4, 5, 6):
                    b = from_expr(out.args[0], fmemo)
                    if b is not None and not b.is_rational():
                        base_node = api.rebuild(out, [out.args[0], api.rational(1, q.denominator, x.context)])
                        r = _denest_node(base_node, b, q.denominator, 1, x.context, larger, deadline)
                        if r is not None:
                            out = r ** api.number(q.numerator, x.context) if q.numerator != 1 else r
        memo[x] = out
        return out

    return go(e)


# ------------------------------------------------------------------------------------------ rationalising

def _radden(x, fmemo) -> bool:
    """True when x has a power with a negative exponent whose base is a nonrational algebraic number, or a
    negative fractional power of a rational (1/sqrt(2))."""
    stack, seen = [x], set()
    while stack:
        t = stack.pop()
        if t in seen:
            continue
        seen.add(t)
        if t.kind == "pow" and t.args[1].kind == "number":
            try:
                q = _frac(t.args[1])
            except (TypeError, ValueError):
                q = None
            if q is not None and q < 0:
                b = from_expr(t.args[0], fmemo)
                if b is not None and (not b.is_rational() or q.denominator != 1):
                    return True
        if t.kind in ("add", "mul", "pow", "call"):
            stack.extend(t.args)
    return False


def _is_sqrt_term(t) -> bool:
    if t.kind == "pow":
        ex = t.args[1]
        return ex.kind == "number" and _safe_frac(ex) is not None and _safe_frac(ex).denominator == 2
    if t.kind == "mul":
        return any(_is_sqrt_term(a) for a in t.args)
    return False


def _safe_frac(e):
    try:
        return _frac(e)
    except (TypeError, ValueError):
        return None


def _sqrt_count(e) -> int:
    if _is_sqrt_term(e):
        return 1
    if e.kind in ("add", "mul", "pow") and e.args:
        return sum(_sqrt_count(a) for a in e.args)
    return 0


def _conjugate(base):
    """(conjugate, a^2 - b^2) of an add with square-root terms, or None."""
    if base.kind != "add":
        return None
    R = [t for t in base.args if _is_sqrt_term(t)]
    N = [t for t in base.args if not _is_sqrt_term(t)]
    if not R:
        return None
    if N:
        A, B = api.add(*N) if len(N) > 1 else N[0], api.add(*R) if len(R) > 1 else R[0]
    elif len(R) >= 2:
        A, B = R[0], api.add(*R[1:]) if len(R) > 2 else R[1]
    else:
        return None
    return A - B, api.expand(A * A - B * B)


def _rationalize_symbolic_base(base, conditions):
    """(factor, new_base) with base^-1 = factor / new_base, conjugating square-root sums."""
    factor, cur = None, base
    for _ in range(4):
        c = _conjugate(cur)
        if c is None:
            break
        conj, new = c
        if _sqrt_count(new) >= _sqrt_count(cur) and api.leaf_count(new) > 4 * api.leaf_count(cur):
            break
        factor = conj if factor is None else api.expand(factor * conj)
        cur = new
        if _sqrt_count(cur) == 0:
            break
    if factor is None:
        return None
    return factor, cur


def rationalize_denominator(expr, symbolic: bool = False, report: bool = False):
    """Rationalise denominators.

    Numeric algebraic subexpressions are replaced by their canonical form over a power basis with a rational
    denominator. With ``symbolic=True`` sums of square roots with symbols in a denominator are multiplied by
    the conjugate (``1/(sqrt(x)+sqrt(y)) -> (sqrt(x)-sqrt(y))/(x-y)``). ``report=True`` returns
    ``{"value", "conditions"}`` where the conditions are the nonvanishing of each new denominator.

    >>> from wolfsymb import parse
    >>> rationalize_denominator(parse("1/(1+sqrt(2))"))
    sqrt(2) - 1
    """
    e = api._as_expr(expr)
    conditions: list = []
    value = _rationalize(e, symbolic, conditions)
    if not report:
        return value
    return {"value": value, "conditions": sorted(set(conditions), key=str)}


def _rationalize(e, symbolic, conditions):
    fmemo, memo = {}, {}
    ctx = e.context

    def go(x):
        if x in memo:
            return memo[x]
        out = x
        k = x.kind
        elt = from_expr(x, fmemo) if k in ("add", "mul", "pow") else None
        if elt is not None:
            if _radden(x, fmemo):
                out = to_expr(elt, ctx)
        elif k == "call" and x.args:
            args = [go(a) for a in x.args]
            if any(a is not b for a, b in zip(args, x.args)):
                out = api.rebuild(x, args)
        elif k in ("add", "mul"):
            num, rest = [], []
            for a in x.args:
                v = from_expr(a, fmemo)
                (num if v is not None else rest).append(a if v is None else (a, v))
            changed = False
            if num and any(_radden(a, fmemo) for a, _ in num):
                acc = Elt() if k == "add" else Elt.const(1)
                for _, v in num:
                    acc = acc + v if k == "add" else acc * v
                num_terms = [to_expr(acc, ctx)]
                changed = True
            else:
                num_terms = [a for a, _ in num]
            rest2 = [go(a) for a in rest]
            changed = changed or any(a is not b for a, b in zip(rest2, rest))
            if changed:
                parts = num_terms + rest2
                out = api.add(*parts) if k == "add" else api.mul(*parts)
        elif k == "pow":
            base, ex = x.args
            n = _safe_frac(ex) if ex.kind == "number" else None
            if symbolic and n is not None and n.denominator == 1 and n < 0:
                r = _rationalize_symbolic_base(go(base), conditions)
                if r is not None:
                    factor, newbase = r
                    out = (factor / newbase) ** api.number(int(-n), ctx)
                    conditions.append(api.ne(newbase, 0))
            if out is x:
                b2 = go(base)
                if b2 is not base:
                    out = api.rebuild(x, [b2, ex])
        memo[x] = out
        return out

    return go(e)


# ------------------------------------------------------------------------------------------ simplify hook

def simplify_pass(e, denest_on=True, rationalize=None):
    """(expression, conditions) after denesting and rationalising, for ``simplify``.

    ``rationalize``: None or "numeric" (default: numeric algebraic denominators), True or "always" (also symbolic
    conjugates with conditions), False (off). Cheap pre-check: expressions without fractional powers are
    returned unchanged after one traversal."""
    if rationalize is None:
        rationalize = "numeric"
    if not (denest_on or rationalize) or not has_radicals(e):
        return e, []
    conditions: list = []
    if denest_on:
        e = denest(e, cheap=True)
    if rationalize:
        before = e
        e = _rationalize(e, rationalize is True or rationalize == "always", conditions)
        if denest_on:
            e = denest(e, cheap=True)
        # numeric rationalisation is kept only when it does not make the expression larger
        # (1/(sqrt(2)+1) -> sqrt(2)-1 shrinks; 1/(2^(1/3)+1) and 1/(1+sqrt(2)+sqrt(3)) grow and stay as written)
        if rationalize != "always" and rationalize is not True and api.leaf_count(e) > api.leaf_count(before):
            e = before
    return e, conditions


# ------------------------------------------------------------------------------------------ script

def _truthy(v) -> bool:
    return v is True or str(v).lower() == "true"


SCRIPT_FUNCTIONS = {
    "rationalizeDenominator": lambda e, *opts: rationalize_denominator(e, symbolic=bool(opts) and _truthy(opts[0])),
    "denest": lambda e, *opts: denest(e, larger=bool(opts) and _truthy(opts[0])),
}
