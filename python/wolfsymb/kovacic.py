"""Kovacic's algorithm: Liouvillian solutions of y'' + a(x) y' + b(x) y = 0 with rational a, b (core plan C7).

The equation is reduced to u'' = r u, r = a^2/4 + a'/2 - b, u = y exp(1/2 int a). The three cases of Kovacic's
algorithm are run in turn after the necessary conditions on the pole orders of r and on the order of r at
infinity:

* case 1 (reducible, a solution exp(int w) with w rational): the exponent sets alpha_c^+- of each pole and of
  infinity are combined with a dynamic programme over the *values* of d = alpha_inf - sum alpha_c (families
  with equal sums are merged, so poles of equal type do not give 2^k searches), and only families with d a
  non-negative integer not above a cap are tried;
* case 2 (the Riccati equation has an algebraic solution of degree 2): the sets E_c are combined in the same way;
  the polynomial P is found from the third-order equation by linear algebra over Q, the solutions are
  sqrt(U) exp(+- (K/2) int dx/U) with U = exp(int phi) = P prod (x - c)^(e_c/2) and K^2 = Delta U^2 a constant
  (Delta = 4r - 2 phi' - phi^2), a trigonometric pair when K^2 < 0;
* case 3 (finite primitive Galois group, n = 4, 6, 12): the sets E_c and the recursion for P_i are run and
  the polynomial of degree n satisfied by w is returned in the result; the solutions are written out by Klein's
  theorem as 2F1 of a rational pullback z = f(x) of the standard hypergeometric equation of the group (exponent
  differences 1/2, 1/3 and 1/3, 1/4 or 1/5): f = lam (S h)^-3, lam S^2 h^3 or lam (S h^3)^-1 from the semi-invariant
  S of degree n and its Hessian S^2 h (h rational: n(n-1)(L' + L^2 - n r) - (n-1)^2 L^2, L = S'/S), lam from one
  sample point, the identity r = -Q(f) f'^2 - {f, x}/2 checked exactly (over Q, or Q(i) with a real f).

A second solution after case 1 is the reduction of order y1 int dx / y1^2, kept as an unevaluated integral
`integral(f, x)` when the integrator does not close it. Every solution is checked against the equation before
it is returned (the integrals are replaced by a symbol W with W' = f and differentiated by the chain rule).

Arithmetic is exact over Q (own dense polynomials on Fractions; there is no python-flint). Square roots of
rationals are carried as sums of rational multiples of sqrt(m), m squarefree, so that an irrational exponent
cancelling in d is recognised.

Number fields. Kovacic's algorithm works over any field of constants that contains the poles of r and the square
roots it takes (Kovacic 1986 section 1; Ulmer-Weil 1996). When the denominator of r (or of a) has irreducible factors
of degree > 1 over Q that Q(i) does not split, or a leading coefficient of [sqrt r] is not a square, the computation is
rerun over a number field K = Q(theta): the splitting field of those factors (numberfield.splitting_field, primitive
element and arithmetic in Q[t]/(h)), extended by the square roots that turn out to be needed (sqrt of a leading
coefficient, i). The field elements are the class NQ (coordinates in 1, theta, ..., theta^(d-1)), swapped in for
Fraction like GQ; the poles are the roots of the factors as elements of K, so conjugate exponents cancel exactly in
d. The solutions print in the generators (sqrt(2), root(x^3 - 2, k), I); in exp(int w) the factors (x - c)^e of
conjugate poles with equal e are grouped into q(x)^e (q the factor over Q) and a pair with opposite e into
((x - c1)/(x - c2))^e. Over K each solution is verified exactly in K(x): its logarithmic derivative is rebuilt from
the returned expression (powers with constant exponents, exp of rational functions) and substituted into the
Riccati equation (for y1 W, W' = g, also 2 y1'/y1 + g'/g + a = 0; for case 2 additionally g^2 against the constant
K, exactly at one point with algebraic numbers). Field degree at most 16 (sqrt of irrational exponents that are not
squares in K are kept symbolic: such a search no longer proves case 4).

Algorithms and credits:
  Kovacic, J. J., "An algorithm for solving second order linear homogeneous differential equations",
    J. Symbolic Computation 2 (1986) 3-43 (cases 1-3, the sets E_c, the recursions for P).
  Ulmer, F. and Weil, J.-A., "Note on Kovacic's algorithm", J. Symbolic Computation 22 (1996) 179-200
    (the exponent sets of case 2 and the construction of the solutions from U and a constant, the bounds on d).
  van Hoeij, M. and Weil, J.-A., "An algorithm for computing invariants of differential Galois groups",
    J. Pure Appl. Algebra 117-118 (1997) 353-379 (the case structure by the possible groups).
  van Hoeij, M. and Weil, J.-A., "Solving second order linear differential equations with Klein's theorem",
    ISSAC 2005, 340-347 (case 3 as a pullback of the standard equation; the map from invariants).
  Klein, F., "Vorlesungen ueber das Ikosaeder" (1884) (the invariants and the quotient maps of the groups).
  Smith, J. A., "A discussion and implementation of Kovacic's algorithm for ordinary differential
    equations", thesis, 2015 (pole-order necessary conditions and the search organisation).
  Number fields: Kovacic 1986 (the algorithm over any field containing the poles), Ulmer-Weil 1996 (the same over
    algebraic extensions of Q); the splitting field and primitive element from numberfield.py (Trager 1976, Loos 1983).
Complexity: with k poles, p distinct values of d and degree bound D, case 1 and 2 cost O(k * v) for the
dynamic programme (v = distinct partial sums) plus, per candidate, one linear system of size D over Q
(O(D^3) Fraction operations). The cap `max_degree` (default 80) bounds D.
"""

from __future__ import annotations

import contextvars
import signal
import threading
from fractions import Fraction as Fr
from math import gcd as _gcd

from .errors import UnsupportedDomainError

Fraction_ = Fr          # the field of the computation: Q, or Q(i) (class GQ) after _NeedGaussian

VERIFIED = contextvars.ContextVar("wolfsymb_kovacic_verified", default=False)   # set when dsolve's basis came from here

__all__ = ["VERIFIED", "kovacic", "kovacic_basis", "KovacicResult"]


class _NeedGaussian(Exception):
    """The computation needs i = sqrt(-1) (a negative rational square, or poles at +- i s): rerun over Q(i)."""


class GQ:
    """An element a + b i of Q(i) (a, b Fractions); mixes with ints and Fractions."""

    __slots__ = ("re", "im")

    def __init__(self, a=0, b=1):
        if isinstance(a, GQ):
            self.re, self.im = a.re, a.im
        else:
            self.re, self.im = Fraction_(a, b), Fraction_(0)

    @classmethod
    def c(cls, re, im):
        z = cls(0)
        z.re, z.im = Fraction_(re), Fraction_(im)
        return z

    @staticmethod
    def _co(o):
        if isinstance(o, GQ):
            return o
        if isinstance(o, (int, Fraction_)):
            return GQ(o)
        return None

    def __add__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else GQ.c(s.re + o.re, s.im + o.im)

    __radd__ = __add__

    def __neg__(s):
        return GQ.c(-s.re, -s.im)

    def __sub__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else GQ.c(s.re - o.re, s.im - o.im)

    def __rsub__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else o - s

    def __mul__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else GQ.c(s.re * o.re - s.im * o.im, s.re * o.im + s.im * o.re)

    __rmul__ = __mul__

    def __truediv__(s, o):
        o = GQ._co(o)
        if o is None:
            return NotImplemented
        n = o.re * o.re + o.im * o.im
        return GQ.c((s.re * o.re + s.im * o.im) / n, (s.im * o.re - s.re * o.im) / n)

    def __rtruediv__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else o / s

    def __eq__(s, o):
        o = GQ._co(o)
        return NotImplemented if o is None else s.re == o.re and s.im == o.im

    def __hash__(s):
        return hash((s.re, s.im))

    def __bool__(s):
        return bool(s.re) or bool(s.im)

    def __lt__(s, o):
        o = GQ._co(o)
        return (s.re, s.im) < (o.re, o.im)

    def conj(s):
        return GQ.c(s.re, -s.im)

    def __repr__(s):
        return f"({s.re}+{s.im}i)"


class _NeedField(UnsupportedDomainError):
    """The computation needs a number field: poles at roots of irreducible factors of degree > 1 (polys: extra
    polynomials over Q, expressions in wsKovZ, whose roots must lie in it) or square roots (algs: AlgNums to adjoin).
    An UnsupportedDomainError for the helpers used outside kovacic() (_exp_int over Q in calculus.py)."""

    def __init__(self, polys=(), algs=()):
        super().__init__("kovacic: a number field is needed (poles that are roots of irreducible polynomials of "
                         "degree > 1, or a square root outside the field); kovacic() reruns over it")
        self.polys, self.algs = list(polys), list(algs)


class _NFS:
    """State of the current number field K (set by _nf_install while Fr is NQ)."""
    nf = None            # numberfield.NumberField
    F = None             # its _Field (Q[t]/(h))
    zeros = ()           # (0,) * (d - 1)
    poles = []           # roots in K (NQ) of the factors over Q of the denominators
    groups = []          # [(monic factor over Q as Fractions, [its roots in K])]
    expr_cache = {}
    const_cache = {}
    sqrt_cache = {}


class NQ:
    """An element of the number field K = Q[t]/(h) of _NFS (coordinates in 1, t, ..., t^(d-1)); mixes with ints
    and Fractions like Fraction."""

    __slots__ = ("c",)

    def __init__(self, a=0, b=1):
        if isinstance(a, NQ):
            self.c = a.c
        else:
            self.c = (Fraction_(a, b),) + _NFS.zeros

    @staticmethod
    def _mk(c):
        z = NQ.__new__(NQ)
        z.c = c
        return z

    @staticmethod
    def _co(o):
        if isinstance(o, NQ):
            return o.c
        if isinstance(o, (int, Fraction_)):
            return (Fraction_(o),) + _NFS.zeros
        return None

    def is_rational(s):
        return not any(s.c[1:])

    def __add__(s, o):
        if isinstance(o, (int, Fraction_)):
            return NQ._mk((s.c[0] + o,) + s.c[1:])
        o = NQ._co(o)
        return NotImplemented if o is None else NQ._mk(tuple(u + v for u, v in zip(s.c, o)))

    __radd__ = __add__

    def __neg__(s):
        return NQ._mk(tuple(-u for u in s.c))

    def __sub__(s, o):
        if isinstance(o, (int, Fraction_)):
            return NQ._mk((s.c[0] - o,) + s.c[1:])
        o = NQ._co(o)
        return NotImplemented if o is None else NQ._mk(tuple(u - v for u, v in zip(s.c, o)))

    def __rsub__(s, o):
        return (-s) + o

    def __mul__(s, o):
        if isinstance(o, (int, Fraction_)):
            return NQ._mk(tuple(u * o for u in s.c))
        o = NQ._co(o)
        if o is None:
            return NotImplemented
        if not any(o[1:]):
            return NQ._mk(tuple(u * o[0] for u in s.c))
        if not any(s.c[1:]):
            return NQ._mk(tuple(s.c[0] * v for v in o))
        return NQ._mk(_NFS.F.mul(s.c, o))

    __rmul__ = __mul__

    def _inv(s):
        if not any(s.c[1:]):
            return NQ._mk((1 / s.c[0],) + _NFS.zeros)
        if not any(s.c):
            raise ZeroDivisionError("NQ division by zero")
        return NQ._mk(_NFS.F.inv(s.c))

    def __truediv__(s, o):
        if isinstance(o, (int, Fraction_)):
            return NQ._mk(tuple(u / o for u in s.c))
        o = NQ._co(o)
        return NotImplemented if o is None else s * NQ._mk(o)._inv()

    def __rtruediv__(s, o):
        o = NQ._co(o)
        return NotImplemented if o is None else NQ._mk(o) * s._inv()

    def __eq__(s, o):
        o = NQ._co(o)
        return NotImplemented if o is None else s.c == o

    def __hash__(s):
        return hash(s.c[0]) if not any(s.c[1:]) else hash(s.c)

    def __bool__(s):
        return any(s.c)

    def __lt__(s, o):                                       # an arbitrary total order (for sorted(poles))
        return s.c < NQ._co(o)

    def __repr__(s):
        return f"NQ{s.c}"


def _nf_alg(v):
    """The algebraic number (AlgNum) of a field element (Fraction, GQ or NQ)."""
    from ._core import AlgNum
    if isinstance(v, NQ):
        return _NFS.nf._eval_alg(v.c)
    if isinstance(v, GQ):
        re = AlgNum.rational(str(v.re.numerator), str(v.re.denominator))
        return re.add(AlgNum.imaginary_unit().mul(AlgNum.rational(str(v.im.numerator), str(v.im.denominator))))
    v = Fraction_(v)
    return AlgNum.rational(str(v.numerator), str(v.denominator))


def _nf_sqrt(z):
    """sqrt(z) as an element of K when z is a square in K, else None."""
    if not z:
        return NQ(0)
    if z.is_rational():
        q = z.c[0]
        if q > 0:
            from math import isqrt
            n, d = q.numerator, q.denominator
            sn, sd = isqrt(n), isqrt(d)
            if sn * sn == n and sd * sd == d:
                return NQ(Fraction_(sn, sd))
    if z.c in _NFS.sqrt_cache:
        return _NFS.sqrt_cache[z.c]
    out = None
    s = _nf_alg(z).sqrt()
    if _NFS.F.d % s.degree() == 0:
        try:
            out = NQ._mk(tuple(_NFS.nf._coordinates(s)))
        except UnsupportedDomainError:
            out = None
    _NFS.sqrt_cache[z.c] = out
    return out


def _conj(c):
    return c.conj() if isinstance(c, GQ) else c


def _real(q):
    """q as a Fraction when it is real (an element of Q(i) with zero imaginary part, or a rational element of K)."""
    if isinstance(q, GQ):
        if q.im:
            raise UnsupportedDomainError("kovacic: complex exponents are not supported")
        return q.re
    if isinstance(q, NQ):
        if not q.is_rational():
            raise UnsupportedDomainError("kovacic: irrational exponents are not supported here")
        return q.c[0]
    return q


def _c_expr(c):
    from .api import I, rational
    if isinstance(c, GQ):
        re = rational(c.re.numerator, c.re.denominator)
        return re + rational(c.im.numerator, c.im.denominator) * I if c.im else re
    if isinstance(c, NQ):
        if c.is_rational():
            return rational(c.c[0].numerator, c.c[0].denominator)
        e = _NFS.expr_cache.get(c.c)
        if e is None:
            e = _NFS.expr_cache[c.c] = _NFS.nf.to_expr(c.c)
        return e
    return rational(c.numerator, c.denominator)


_PRIME = (1 << 61) - 1


class Zp:
    """An element of Z/p (p = 2^61 - 1): the family loops first test the linear systems for P modulo p (a system
    without a solution mod p has none over Q; only candidates that pass are redone exactly)."""

    __slots__ = ("v",)

    def __init__(self, a=0, b=1):
        if isinstance(a, Zp):
            self.v = a.v
        elif isinstance(a, int) and b == 1:
            self.v = a % _PRIME
        else:
            q = Fraction_(a, b)
            self.v = q.numerator % _PRIME * pow(q.denominator % _PRIME, -1, _PRIME) % _PRIME

    @staticmethod
    def _co(o):
        if isinstance(o, Zp):
            return o.v
        if isinstance(o, int):
            return o % _PRIME
        if isinstance(o, Fraction_):
            return o.numerator % _PRIME * pow(o.denominator % _PRIME, -1, _PRIME) % _PRIME
        return None

    def _new(self, v):
        z = Zp.__new__(Zp)
        z.v = v % _PRIME
        return z

    def __add__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(s.v + o)

    __radd__ = __add__

    def __neg__(s):
        return s._new(-s.v)

    def __sub__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(s.v - o)

    def __rsub__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(o - s.v)

    def __mul__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(s.v * o)

    __rmul__ = __mul__

    def __truediv__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(s.v * pow(o, -1, _PRIME))

    def __rtruediv__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s._new(o * pow(s.v, -1, _PRIME))

    def __eq__(s, o):
        o = Zp._co(o)
        return NotImplemented if o is None else s.v == o

    def __hash__(s):
        return hash(s.v)

    def __bool__(s):
        return s.v != 0


class _modp:
    """Context manager: Fr = Zp (field arithmetic mod p) for the pre-test of a family."""

    def __enter__(self):
        g = globals()
        self.old = g["Fr"]
        g["Fr"] = Zp
        return self

    def __exit__(self, *exc):
        globals()["Fr"] = self.old
        return False


# ---------------------------------------------------------------- dense polynomials over Q (low -> high)

def _trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def _padd(a, b):
    n = max(len(a), len(b))
    return _trim([(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(n)])


def _pneg(a):
    return [-c for c in a]


def _psub(a, b):
    return _padd(a, _pneg(b))


def _pmul(a, b):
    if not a or not b:
        return []
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                out[i + j] += ca * cb
    return _trim(out)


def _pscale(a, c):
    return _trim([c * v for v in a]) if c else []


def _pder(a):
    return _trim([i * a[i] for i in range(1, len(a))])


def _pdivmod(a, b):
    a = list(a)
    q = [Fr(0)] * max(0, len(a) - len(b) + 1)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        q[k] = c
        for i, cb in enumerate(b):
            a[i + k] -= c * cb
        _trim(a)
    return _trim(q), a


def _pgcd(a, b):
    while b:
        a, b = b, _pdivmod(a, b)[1]
    return _pscale(a, 1 / a[-1]) if a else []


def _pshift(p, c):
    """p(z + c) as a polynomial in z (Horner)."""
    out = []
    for coef in reversed(p):
        out = _padd(_pmul(out, [Fr(c), Fr(1)]), [coef])
    return out


def _peval(p, v):
    r = Fr(0)
    for coef in reversed(p):
        r = r * v + coef
    return r


def _lcm(a, b):
    g = _pgcd(a, b)
    return _pmul(a, _pdivmod(b, g)[0])


class RF:
    """A rational function n/d over Q in lowest terms with monic denominator."""

    __slots__ = ("n", "d")
    lazy = False             # True: skip the gcd normalisation (inside the family loops; call .reduced() after)

    def __init__(self, n, d=None):
        n = _trim([Fr(c) for c in n])
        d = _trim([Fr(c) for c in (d if d is not None else [1])])
        if not n:
            self.n, self.d = [], [Fr(1)]
            return
        if RF.lazy:
            self.n, self.d = n, d
            return
        g = _pgcd(n, d)
        if len(g) > 1:
            n, d = _pdivmod(n, g)[0], _pdivmod(d, g)[0]
        lc = d[-1]
        self.n, self.d = _pscale(n, 1 / lc), _pscale(d, 1 / lc)

    def __add__(s, o):
        o = _rf(o)
        return RF(_padd(_pmul(s.n, o.d), _pmul(o.n, s.d)), _pmul(s.d, o.d))

    __radd__ = __add__

    def __neg__(s):
        return RF(_pneg(s.n), s.d)

    def __sub__(s, o):
        return s + (-_rf(o))

    def __rsub__(s, o):
        return _rf(o) - s

    def __mul__(s, o):
        o = _rf(o)
        return RF(_pmul(s.n, o.n), _pmul(s.d, o.d))

    __rmul__ = __mul__

    def inv(s):
        return RF(s.d, s.n)

    def __truediv__(s, o):
        return s * _rf(o).inv()

    def __pow__(s, k):
        out = RF([1])
        base = s if k >= 0 else s.inv()
        for _ in range(abs(k)):
            out = out * base
        return out

    def der(s):
        return RF(_psub(_pmul(_pder(s.n), s.d), _pmul(s.n, _pder(s.d))), _pmul(s.d, s.d))

    def reduced(s):
        lazy, RF.lazy = RF.lazy, False
        try:
            return RF(s.n, s.d)
        finally:
            RF.lazy = lazy

    def is_zero(s):
        return not s.n

    def is_const(s):
        return len(s.d) == 1 and len(s.n) <= 1

    def const(s):
        return s.n[0] if s.n else Fr(0)


def _rf(o):
    return o if isinstance(o, RF) else RF([o])


def _mono(k):
    return RF([0] * k + [1])


def _lin(c):
    return RF([-Fr(c), 1])          # x - c


# ---------------------------------------------------------------- sums of rational multiples of sqrt(m)

def _sqf(n: int):
    """n = s^2 m with m squarefree: (s, m) (trial division; the numbers here are small)."""
    s, m, p = 1, 1, 2
    while p * p <= n:
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        s *= p ** (k // 2)
        m *= p ** (k % 2)
        p += 1 if p == 2 else 2
    return s, m * n if n > 1 else m


def _rad(q):
    """sqrt(q) as a Rad: a tuple of (squarefree radicand, coefficient in the field); a negative square is i s
    over Q(i) and raises _NeedGaussian over Q. Over a number field K: the root in K when q is a square there, i
    adjoined for a negative rational square, else a symbolic radical (an int key for a rational, ("K", coordinates)
    otherwise) that marks the search as no longer a proof of case 4 (radicals may be dependent over K)."""
    if isinstance(q, NQ):
        if not q:
            return ()
        s = _nf_sqrt(q)
        if s is not None:
            return ((1, s),)
        _Search.complete = False
        if not q.is_rational():
            return ((("K", q.c), NQ(1)),)
        q = q.c[0]
        aq = abs(q)
        s, m = _sqf(aq.numerator * aq.denominator)
        if q < 0 and m == 1:
            from ._core import AlgNum
            raise _NeedField(algs=[AlgNum.imaginary_unit()])
        return (((-m if q < 0 else m), NQ(Fraction_(s, aq.denominator))),)
    q = _real(q)
    if q == 0:
        return ()
    neg = q < 0
    aq = abs(q)
    s, m = _sqf(aq.numerator * aq.denominator)
    coef = Fraction_(s, aq.denominator)
    if neg and m == 1:
        if Fr is GQ:
            return ((1, GQ.c(0, coef)),)
        raise _NeedGaussian
    return (((-m if neg else m), Fr(coef)),)


def _radadd(a, b, cb=1):
    d = dict(a)
    for k, v in b:
        d[k] = d.get(k, 0) + cb * v
    return tuple(sorted(((k, v) for k, v in d.items() if v != 0), key=_radkey))


def _radkey(kv):
    k = kv[0]
    return (0, k, ()) if isinstance(k, int) else (1, 0, k[1])


def _radscale(a, c):
    return tuple((k, v * c) for k, v in a) if c else ()


def _rat(c):
    return ((1, Fr(c)),) if c else ()


def _int_value(a):
    """The integer a stands for, or None."""
    if not a:
        return 0
    if len(a) == 1 and a[0][0] == 1:
        v = a[0][1]
        if isinstance(v, GQ):
            if v.im:
                return None
            v = v.re
        elif isinstance(v, NQ):
            if not v.is_rational():
                return None
            v = v.c[0]
        if v.denominator == 1:
            return int(v)
    return None


def _ratsqrt(q):
    """sqrt of a square of the field (Q, Q(i) or K), else None."""
    if isinstance(q, NQ):
        return _nf_sqrt(q)
    try:
        r = _rad(q)
    except UnsupportedDomainError:
        return None
    return r[0][1] if len(r) == 1 and r[0][0] == 1 else None


def _rad_expr(a):
    from .api import number, sqrt
    out = number(0)
    for k, v in a:
        t = _c_expr(v)
        if k != 1:
            t = t * sqrt(number(k))
        out = out + t
    return out


# ---------------------------------------------------------------- expression <-> RF

def _fr(c):
    if isinstance(c, (int, Fraction_)):
        return Fr(c)
    if not c.is_number():
        raise UnsupportedDomainError("kovacic: the coefficients must be rational numbers and functions of x")
    v = c.to_python()
    if isinstance(v, (int, Fraction_)):
        return Fr(v)
    raise UnsupportedDomainError("kovacic: the coefficients must be rational")


def _to_rf(e, x):
    from .api import coefficients, fraction, together
    n, d = fraction(together(e))
    pn = coefficients(n, x) if n != 0 else {}
    pd = coefficients(d, x)
    ln = [Fr(0)] * (max(pn) + 1) if pn else []
    for k, c in pn.items():
        ln[k] = _fr(c)
    ld = [Fr(0)] * (max(pd) + 1)
    for k, c in pd.items():
        ld[k] = _fr(c)
    return RF(ln, ld)


def _poly_expr(p, x):
    from .api import number
    out = number(0)
    for k, c in enumerate(p):
        if c:
            out = out + _c_expr(c) * x ** k
    return out


def _rf_expr(f, x):
    return _poly_expr(f.n, x) / _poly_expr(f.d, x) if len(f.d) > 1 else _poly_expr(f.n, x)


# ---------------------------------------------------------------- local data

def _poles(r):
    """{c: order} for the denominator of r; every pole must lie in Q (or Q(i): quadratic factors with
    negative square discriminant, after _NeedGaussian)."""
    out = {}
    d = r.d
    if len(d) == 1:
        return out
    if Fr is NQ:
        return _nf_poles(d)
    from .api import coefficients, factor, symbol
    z = symbol("wsKovZ")
    f = factor(_poly_expr(d, z))
    for fac in (f.args if f.kind == "mul" else [f]):
        k = 1
        if fac.kind == "pow" and fac.args[1].is_number():
            k = int(fac.args[1].to_python())
            fac = fac.args[0]
        if fac.is_number():
            continue
        cs = coefficients(fac, z)
        deg = max(cs)
        if deg == 1:
            out[-_fr(cs.get(0, 0)) / _fr(cs[1])] = k
            continue
        if deg == 2:
            a, b, c = _fr(cs[2]), _fr(cs.get(1, 0)), _fr(cs.get(0, 0))
            disc = b * b - 4 * a * c
            if _real(disc) < 0:
                sq = _ratsqrt(-disc)
                if sq is not None:
                    if Fr is GQ:
                        s = _real(sq)
                        out[GQ.c(-b.re / (2 * a.re), s / (2 * a.re))] = k
                        out[GQ.c(-b.re / (2 * a.re), -s / (2 * a.re))] = k
                        continue
                    raise _NeedGaussian
        # a factor that neither Q nor Q(i) splits: rerun over its splitting field (with the denominators of r and a)
        raise _NeedField(polys=[] if Fr is GQ else [_poly_expr(d, z)])
    return out


def _nf_poles(d):
    """{c: order} for a polynomial d over K: division by the known roots in K (_NFS.poles), then a factorisation
    over K (numberfield) for what is left; roots outside K raise UnsupportedDomainError."""
    out = {}
    rem = list(d)
    for c in _NFS.poles:
        k = 0
        while len(rem) > 1:
            q = [Fr(0)] * (len(rem) - 1)
            acc = Fr(0)
            for i in range(len(rem) - 1, 0, -1):          # synthetic division by x - c
                acc = acc * c + rem[i]
                q[i - 1] = acc
            if acc * c + rem[0]:
                break
            rem, k = q, k + 1
        if k:
            out[c] = k
        if len(rem) <= 1:
            return out
    from .numberfield import _Ops, _factor_dict
    F = _NFS.F
    ops = _Ops(F, 1)
    _, facs = _factor_dict(_NFS.nf, ops, {(i,): NQ(v).c for i, v in enumerate(rem) if v}, 1)
    for f, k in facs:
        if ops.degree(f, 0) != 1:
            raise UnsupportedDomainError("kovacic: a denominator has roots outside the number field of the poles")
        c = -NQ._mk(f.get((0,), F.zero)) / NQ._mk(f[(1,)])
        out[c] = out.get(c, 0) + k
        _NFS.poles.append(c)
    return out


def _laurent(r, c, m):
    """{k: r_k} for k = -m, ..., -1 of r = sum r_k (x - c)^k at a pole of order m."""
    N, D = _pshift(r.n, c), _pshift(r.d, c)
    val = next(i for i, v in enumerate(D) if v)
    Du = D[val:]
    q = []
    for j in range(m):
        s = N[j] if j < len(N) else Fr(0)
        for i in range(max(0, j - len(Du) + 1), j):
            s -= q[i] * Du[j - i]
        q.append(s / Du[0])
    return {j - val: q[j] for j in range(m)}


def _at_inf(r, kmin):
    """(e, g) with r = sum_j g[j] x^(e - j), j = 0 ... e - kmin (e = deg n - deg d)."""
    e = len(r.n) - len(r.d)
    L = max(0, e - kmin) + 1
    Nr, Dr = list(reversed(r.n)), list(reversed(r.d))
    q = []
    for j in range(L):
        s = Nr[j] if j < len(Nr) else Fr(0)
        for i in range(max(0, j - len(Dr) + 1), j):
            s -= q[i] * Dr[j - i]
        q.append(s / Dr[0])
    return e, q


def _ginf(r):
    cache = {}

    def g(k):
        if k not in cache:
            e, q = _at_inf(r, min(k, -3))
            j = e - k
            cache[k] = q[j] if 0 <= j < len(q) else Fr(0)
        return cache[k]
    return g


def _split(rf):
    """(polynomial part, {c: {j: coefficient of (x - c)^-j}}) of the partial fractions of rf."""
    polar, rest = {}, rf
    for c, m in _poles(rf).items():
        lau = _laurent(rf, c, m)
        polar[c] = {-k: v for k, v in lau.items()}
        for k, v in lau.items():
            rest = rest - RF([v]) * _lin(c) ** k
    return rest.n, polar


def _exp_int(rf, x):
    """exp(int rf dx) as an expression: the logarithmic parts become powers (x - c)^res (conjugate poles with
    a real residue combine to (x^2 - 2 Re(c) x + |c|^2)^res), the rest is exp of a rational function."""
    from .api import exp, log, number
    if Fr is NQ:
        return _exp_int_nf(rf, x)
    poly, polar = _split(rf)
    expo = number(0)
    for k, v in enumerate(poly):
        if v:
            expo = expo + _c_expr(v) * x ** (k + 1) / (k + 1)
    logs = {}
    for c, parts in polar.items():
        for j, v in parts.items():
            if j == 1:
                logs[c] = v
            else:
                expo = expo + _c_expr(v) * (x - _c_expr(c)) ** (1 - j) / (1 - j)
    out, done = number(1), set()
    for c, res in logs.items():
        if c in done:
            continue
        done.add(c)
        cb = _conj(c)
        real_res = not (isinstance(res, GQ) and res.im)
        if isinstance(c, GQ) and c.im and cb in logs and real_res and logs[cb] == _conj(res):
            done.add(cb)
            quad = x ** 2 - 2 * _c_expr(c.re) * x + _c_expr(c.re * c.re + c.im * c.im)
            out = out * quad ** _c_expr(_real(res))
        elif not real_res:
            expo = expo + _c_expr(res) * log(x - _c_expr(c))      # (x - c)^(i s) as exp(i s log(x - c))
        else:
            out = out * (x - _c_expr(c)) ** _c_expr(res)
    return out * exp(expo) if expo != 0 else out


def _exp_int_nf(rf, x):
    """exp(int rf dx) over K: the non-logarithmic part as exp of one rational function (summed in K(x), so that
    conjugate terms combine to coefficients in Q), the logarithmic part as powers: the roots of one factor q over Q
    with equal residues e give q(x)^e; conjugate residues give a rational function over Q whose integral (logs and
    atan with real constants, from the integrator) goes into exp; else ((x - c1)/(x - c2))^e for a pair with opposite
    residues, else one power per pole."""
    from .api import exp, number
    poly, polar = _split(rf)
    rat = RF([0] + [v / (k + 1) for k, v in enumerate(poly)])
    logs = {}
    for c, parts in polar.items():
        for j, v in parts.items():
            if j == 1:
                logs[c] = v
            else:
                rat = rat + RF([v / (1 - j)]) * _lin(c) ** (1 - j)
    out, done = number(1), set()
    for qc, roots in _NFS.groups:
        if len(roots) < 2 or not all(c in logs for c in roots):
            continue
        vals = [logs[c] for c in roots]
        if all(v == vals[0] for v in vals[1:]):
            out = out * _poly_expr(qc, x) ** _c_expr(vals[0])
        else:
            S = RF([0])
            for c, v in zip(roots, vals):
                S = S + RF([v]) * _lin(c).inv()
            F = None
            if all(v.is_rational() for v in S.n + S.d):        # conjugate residues: a rational function over Q
                F = _try_integrate(_rf_expr(S, x), x, seconds=1)   # logs and atan with real constants
            if F is not None:
                out = out * exp(F)
            elif len(roots) == 2 and vals[0] == -vals[1]:
                out = out * ((x - _c_expr(roots[0])) / (x - _c_expr(roots[1]))) ** _c_expr(vals[0])
            else:
                continue
        done.update(roots)
    for c, res in logs.items():
        if c not in done:
            out = out * (x - _c_expr(c)) ** _c_expr(res)
    return out * exp(_rf_expr(rat, x)) if not rat.is_zero() else out


# ---------------------------------------------------------------- families (dynamic programme over sums)

def _families(slots, cap=400):
    """slots: list of option lists [(value as Rad, tag), ...]. {sum: [tuple of tags]} with at most `cap`
    families per distinct sum (families with equal sums are merged: only the sum decides d)."""
    part = {(): [()]}
    for opts in slots:
        new = {}
        for key, fams in part.items():
            for val, tag in opts:
                k2 = _radadd(key, val)
                lst = new.setdefault(k2, [])
                for f in fams:
                    if len(lst) >= cap:
                        break
                    lst.append(f + (tag,))
        part = new
    return part


# ---------------------------------------------------------------- linear algebra for the polynomial P

def _gauss_monic(cols, d):
    """cols[k] = the polynomial L[x^k] as a coefficient list (k = 0 .. d): the monic P = x^d + sum_k<d a_k x^k with
    sum a_k L[x^k] = 0, or None. Gauss-Jordan over Q (Fractions)."""
    rows = max((len(c) for c in cols), default=0)
    A = [[(cols[k][i] if i < len(cols[k]) else Fr(0)) for k in range(d)] + [-(cols[d][i] if i < len(cols[d]) else Fr(0))]
         for i in range(rows)]
    piv, row = [], 0
    for col in range(d):
        p = next((i for i in range(row, rows) if A[i][col] != 0), None)
        if p is None:
            continue
        A[row], A[p] = A[p], A[row]
        inv = 1 / A[row][col]
        A[row] = [v * inv for v in A[row]]
        for i in range(rows):
            if i != row and A[i][col] != 0:
                f = A[i][col]
                A[i] = [vi - f * vr for vi, vr in zip(A[i], A[row])]
        piv.append(col)
        row += 1
    if any(A[i][d] != 0 for i in range(row, rows)):
        return None
    coef = [Fr(0)] * d
    for i, col in enumerate(piv):
        coef[col] = A[i][d]
    return coef + [Fr(1)]


def _solve_monic_apply(apply, d):
    """A monic P of degree d with L[P] = 0 for an operator given as a function poly -> RF (used for case 3)."""
    cols = [apply([Fr(0)] * k + [Fr(1)]) for k in range(d + 1)]
    D = [Fr(1)]
    for c in cols:
        D = _lcm(D, c.d)
    return _gauss_monic([_pmul(c.n, _pdivmod(D, c.d)[0]) for c in cols], d)


def _solve_monic(ops, d):
    """A monic P of degree d with sum_j ops[j] P^(j) = 0 (ops: rational functions): one common denominator for the
    coefficients, then the columns L[x^k] = sum_j A_j k!/(k-j)! x^(k-j) are shifted copies of the A_j (no
    rational-function arithmetic per monomial)."""
    D = [Fr(1)]
    for c in ops:
        if not c.is_zero():
            D = _lcm(D, c.d)
    A = [_pmul(c.n, _pdivmod(D, c.d)[0]) if not c.is_zero() else [] for c in ops]
    cols = []
    for k in range(d + 1):
        col = []
        for j, Aj in enumerate(A):
            if not Aj or j > k:
                continue
            f = 1
            for t in range(j):
                f *= k - t
            col = _padd(col, [Fr(0)] * (k - j) + [f * v for v in Aj])
        cols.append(col)
    return _gauss_monic(cols, d)


def _rf_mod_p(f):
    with _modp():
        lazy, RF.lazy = RF.lazy, True
        try:
            return RF(f.n, f.d)
        finally:
            RF.lazy = lazy


def _passes_mod_p(make_ops, d):
    """Whether the linear system for P (degree d) has a solution modulo p; make_ops() builds the operator
    coefficients (called with Fr = Zp). A division by zero mod p counts as passing (decided exactly later)."""
    with _modp():
        lazy, RF.lazy = RF.lazy, True
        try:
            return _solve_monic(make_ops(), d) is not None
        except ZeroDivisionError:
            return True
        finally:
            RF.lazy = lazy


def _case1_ops(num, T, r_p):
    wl = RF(num, T)
    return [wl.der() + wl * wl - r_p, wl * 2, RF([1])]


def _case2_ops(num, Sn, r_p, rp_p):
    theta = RF(num, Sn)
    t1 = theta.der()
    c1 = theta * theta * 3 + t1 * 3 - r_p * 4
    c0 = t1.der() + theta * t1 * 3 + theta * theta * theta - r_p * theta * 4 - rp_p * 2
    return [c0, c1, theta * 3, RF([1])]


# ---------------------------------------------------------------- search state (completeness and time budget)

import time as _time


class _Search:
    complete = True          # False once the search skipped candidates (degree cap, irrational data, time budget)
    deadline = float("inf")

    @classmethod
    def reset(cls, budget):
        cls.complete = True
        cls.deadline = _time.monotonic() + budget

    @classmethod
    def expired(cls):
        if _time.monotonic() > cls.deadline:
            cls.complete = False
            return True
        return False


# ---------------------------------------------------------------- case 1

def _case1_local(r, c, m):
    """Options at a finite pole c of order m: [(alpha as Rad, {j: coef} of the polar part [sqrt r]_c)] or None."""
    if m == 1:
        return [(_rat(1), {})]
    lau = _laurent(r, c, m)
    if m == 2:
        sig = _rad(1 + 4 * lau[-2])
        opts = [(_radscale(_radadd(_rat(1), sig), Fraction_(1, 2)), {})]
        if sig:
            opts.append((_radscale(_radadd(_rat(1), sig, -1), Fraction_(1, 2)), {}))
        return opts
    if m % 2:
        return None
    n = m // 2
    a = _ratsqrt(lau[-m])
    if a is None:
        raise _NeedField(algs=[_nf_alg(lau[-m]).sqrt()])           # rerun with sqrt of the leading coefficient
    cc = {-n: a}
    for j in range(1, n - 1):                    # c_{-n+j}, j = 1 .. n-2
        s = lau[-m + j] - sum(cc[-n + i] * cc[-n + j - i] for i in range(1, j))
        cc[-n + j] = s / (2 * a)
    bp = lau[-n - 1] - sum(cc[p] * cc[q] for p in cc for q in cc if p + q == -n - 1)
    out = []
    for sgn in (1, -1):
        alpha = _radscale(_rat(n + sgn * bp / a), Fraction_(1, 2))
        out.append((alpha, {-p: sgn * v for p, v in cc.items()}))
    return out


def _case1_inf(r, g, o):
    """Options at infinity: [(alpha, {j: coef} polynomial part of [sqrt r]_inf)] or None."""
    if o > 2:
        return [(_rat(0), {}), (_rat(1), {})]
    if o == 2:
        sig = _rad(1 + 4 * g(-2))
        opts = [(_radscale(_radadd(_rat(1), sig), Fraction_(1, 2)), {})]
        if sig:
            opts.append((_radscale(_radadd(_rat(1), sig, -1), Fraction_(1, 2)), {}))
        return opts
    if o % 2:
        return None
    v = -o // 2
    a = _ratsqrt(g(2 * v))
    if a is None:
        raise _NeedField(algs=[_nf_alg(g(2 * v)).sqrt()])
    cc = {v: a}
    for i in range(1, v + 1):                    # c_{v-i}
        s = g(2 * v - i) - sum(cc[v - k] * cc[v - i + k] for k in range(1, i))
        cc[v - i] = s / (2 * a)
    bp = g(v - 1) - sum(cc[p] * cc[q] for p in cc for q in cc if p + q == v - 1)
    out = []
    for sgn in (1, -1):
        alpha = _radscale(_rat(sgn * bp / a - v), Fraction_(1, 2))
        out.append((alpha, {p: sgn * cv for p, cv in cc.items()}))
    return out


def _case1(r, poles, o, g, max_degree, want=2, max_tries=300):
    cs = sorted(poles)
    slots, Dc, T = [], {}, [Fr(1)]
    for c in cs:
        opts = _case1_local(r, c, poles[c])
        if opts is None:
            return []
        Dc[c] = _pmul([Fr(1)], [Fr(1)])
        n_c = max(1, poles[c] // 2)
        D = [Fr(1)]
        for _ in range(n_c):
            D = _pmul(D, [-Fr(c), Fr(1)])
        Dc[c] = D
        T = _pmul(T, D)
        slots.append([(al, (c, al, pol)) for al, pol in opts])
    inf = _case1_inf(r, g, o)
    if inf is None:
        return []
    # numerator over the common denominator T of each option's rational term (alpha/(x - c) + polar part),
    # computed once per option: the sum over a family is then a sum of polynomials
    termQ = {}
    for slot in slots:
        for al, (c, _, pol) in slot:
            if len(al) > 1 or (al and al[0][0] != 1):
                termQ[(c, al)] = None                   # irrational alpha: omega has coefficients outside the field
                continue
            t = RF([al[0][1] if al else 0]) * _lin(c).inv()
            for j, v in pol.items():
                t = t + RF([v]) * _lin(c) ** (-j)
            termQ[(c, al)] = _pmul(t.n, _pdivmod(Dc[c], t.d)[0]) if not t.is_zero() else []
            termQ[(c, al)] = _pmul(termQ[(c, al)], _pdivmod(T, Dc[c])[0]) if termQ[(c, al)] else []
    fam = _families([[(al, tag) for al, tag in ((a_, t_) for a_, t_ in opts)] for opts in slots])
    cand = []
    for key, fams in fam.items():
        for ai, polyi in inf:
            dd = _int_value(_radadd(ai, key, -1))
            if dd is not None and 0 <= dd:
                if dd > max_degree:
                    _Search.complete = False
                    continue
                for f in fams:
                    cand.append((dd, f, polyi))
            if len(fams) >= 400:
                _Search.complete = False                    # the per-sum family cap truncated the list
    cand.sort(key=lambda t: t[0])
    sols, tries = [], 0
    r_p = _rf_mod_p(r) if Fr is Fraction_ else None
    for dd, f, polyi in cand:
        num = []
        ok = True
        for c, al, _ in f:
            q = termQ[(c, al)]
            if q is None:
                ok = False
                _Search.complete = False
                break
            num = _padd(num, q)
        if not ok:
            continue
        for j, v in polyi.items():
            num = _padd(num, _pmul([Fr(0)] * j + [v], T))
        tries += 1
        if tries > max_tries or _Search.expired():
            _Search.complete = False
            break
        if Fr is Fraction_ and not _passes_mod_p(lambda: _case1_ops(num, T, r_p), dd):
            continue                                        # no polynomial solution even modulo p
        RF.lazy = True
        try:
            wl = RF(num, T)
            P = _solve_monic([wl.der() + wl * wl - r, wl * 2, RF([1])], dd)
        finally:
            RF.lazy = False
        if P is None:
            continue
        wl = wl.reduced()
        key = (tuple(wl.n), tuple(wl.d))
        if all(s[0] != key for s in sols):
            sols.append((key, P, wl))
            if len(sols) >= want:
                break
    return sols


# ---------------------------------------------------------------- case 2

def _case2_E(r, poles, o, g):
    sets = {}
    for c, m in poles.items():
        if m == 1:
            sets[c] = [4]
        elif m == 2:
            sig = _rad(1 + 4 * _laurent(r, c, 2)[-2])
            sets[c] = sorted({v for v in (_int_value(_radadd(_rat(2), sig, k)) for k in (0, 2, -2)) if v is not None})
        else:
            sets[c] = [m]
    if o > 2:
        einf = [0, 2, 4]
    elif o == 2:
        sig = _rad(1 + 4 * g(-2))
        einf = sorted({v for v in (_int_value(_radadd(_rat(2), sig, k)) for k in (0, 2, -2)) if v is not None})
    else:
        einf = [o]
    return sets, einf


def _case2(r, poles, o, g, max_degree, max_tries=300):
    sets, einf = _case2_E(r, poles, o, g)
    cs = sorted(poles)
    if any(not sets[c] for c in cs) or not einf:
        return None
    fam = _families([[(_rat(e), (c, e)) for e in sets[c]] for c in cs])
    cand = []
    for key, fams in fam.items():
        s = _int_value(key)
        if s is None:
            continue
        for ei in einf:
            t = ei - s
            if t >= 0 and t % 2 == 0:
                if t // 2 > max_degree:
                    _Search.complete = False
                    continue
                for f in fams:
                    cand.append((t // 2, f))
        if len(fams) >= 400:
            _Search.complete = False
    cand.sort(key=lambda t: t[0])
    rp = r.der()
    S = RF([1])
    for c in cs:
        S = S * _lin(c)
    Sc = {c: _pdivmod(S.n, [-Fr(c), Fr(1)])[0] for c in cs}
    r_p = _rf_mod_p(r) if Fr is Fraction_ else None
    rp_p = _rf_mod_p(rp) if Fr is Fraction_ else None
    for tries, (dd, f) in enumerate(cand):
        if tries >= max_tries or _Search.expired():
            _Search.complete = False
            break
        num = []
        for c, e in f:
            num = _padd(num, _pscale(Sc[c], Fr(e, 2)))
        if Fr is Fraction_ and not _passes_mod_p(lambda: _case2_ops(num, S.n, r_p, rp_p), dd):
            continue                                        # no polynomial solution even modulo p
        RF.lazy = True
        try:
            theta = RF(num, S.n)
            t1 = theta.der()
            c1 = theta * theta * 3 + t1 * 3 - r * 4
            c0 = t1.der() + theta * t1 * 3 + theta * theta * theta - r * theta * 4 - rp * 2
            P = _solve_monic([c0, c1, theta * 3, RF([1])], dd)
        finally:
            RF.lazy = False
        if P is None:
            continue
        theta = theta.reduced()
        phi = theta + RF(_pder(P), P)
        Delta = r * 4 - phi.der() * 2 - phi * phi
        K2 = Delta * RF(P) * RF(P)
        for c, e in f:
            K2 = K2 * _lin(c) ** e
        if not K2.is_const():
            continue
        return P, f, K2.const(), theta
    return None


# ---------------------------------------------------------------- case 3

def _case3(r, poles, o, g, max_degree, sign=-1, max_tries=100):
    cs = sorted(poles)
    S = RF([1])
    for c in cs:
        S = S * _lin(c)
    Sp = S.der()
    for n in (4, 6, 12):
        slots = []
        for c in cs:
            if poles[c] == 1:
                slots.append([(_rat(12), (c, 12))])
            else:
                sig = _rad(1 + 4 * _laurent(r, c, 2)[-2])
                vals = {v for v in (_int_value(_radadd(_rat(6), sig, Fraction_(12 * k, n))) for k in range(-n // 2, n // 2 + 1))
                        if v is not None}
                if not vals:
                    slots = None
                    break
                slots.append([(_rat(v), (c, v)) for v in sorted(vals)])
        if slots is None:
            continue
        sig = _rad(1 + 4 * g(-2)) if o == 2 else _rad(Fraction_(1))
        einf = {v for v in (_int_value(_radadd(_rat(6), sig, Fraction_(12 * k, n))) for k in range(-n // 2, n // 2 + 1))
                if v is not None}
        fam = _families(slots)
        cand = []
        for key, fams in fam.items():
            s = _int_value(key)
            if s is None:
                continue
            for ei in einf:
                t = Fraction_(n * (ei - s), 12)
                if t.denominator == 1 and 0 <= t:
                    if t > max_degree:
                        _Search.complete = False
                        continue
                    for f in fams:
                        cand.append((int(t), f))
        cand.sort(key=lambda t: t[0])
        if len(cand) > max_tries:
            _Search.complete = False
        for dd, f in cand[:max_tries]:
            if _Search.expired():
                break
            theta = RF([0])
            for c, e in f:
                theta = theta + RF([Fr(n * e, 12)]) * _lin(c).inv()

            def chain(P, theta=theta, n=n):
                Pi = {n: RF([0]) - RF(P), n + 1: RF([0])}
                for i in range(n, -1, -1):
                    Pi[i - 1] = (RF([0]) - S * Pi[i].der() + ((Sp * (n - i)) + sign * S * theta) * Pi[i]
                                 - S * S * r * Pi[i + 1] * ((n - i) * (i + 1)))
                return Pi
            Pp = _solve_monic_apply(lambda P: chain(P)[-1], dd)
            if Pp is not None:
                from math import factorial
                Pi = chain(Pp)
                return n, Pp, [S ** i * Pi[i] * Fraction_(1, factorial(n - i)) for i in range(n + 1)]
    return None


# ---------------------------------------------------------------- case 3 written out: Klein's pullback

_KLEIN = {          # group: (degree n of the semi-invariant S, (a, b) with f = lam S^a h^b, exponent differences)
    # tetrahedral: (Phi / Hess Phi)^3 = 1/(S h)^3 (Phi of degree 4, its Hessian the conjugate semi-invariant)
    "tetrahedral": (4, (-3, -3), (Fr(1, 3), Fr(1, 2), Fr(1, 3))),
    # octahedral: W^3 / t^4 = S^2 h^3 (t of degree 6, W = Hess t of degree 8)
    "octahedral": (6, (2, 3), (Fr(1, 3), Fr(1, 2), Fr(1, 4))),
    # icosahedral: I^5 / H^3 = 1/(S h^3) (I of degree 12, H = Hess I of degree 20)
    "icosahedral": (12, (-1, -3), (Fr(1, 5), Fr(1, 2), Fr(1, 3))),
}


def _semi_invariants(r, poles, o, g, n, max_degree, want=2, max_tries=60):
    """Logarithmic derivatives (RF) of up to `want` distinct semi-invariants of degree n of u'' = r u: values
    P prod (x - c)^(n e_c / 12) of a homogeneous polynomial of degree n in a basis whose logarithmic derivative is
    rational (the n-th symmetric power has a hyperexponential solution; Kovacic's case-3 recursion for P,
    Ulmer-Weil 1996 section 4)."""
    cs = sorted(poles)
    S = RF([1])
    for c in cs:
        S = S * _lin(c)
    Sp = S.der()
    slots = []
    for c in cs:
        if poles[c] == 1:
            slots.append([(_rat(12), (c, 12))])
        else:
            sig = _rad(1 + 4 * _laurent(r, c, 2)[-2])
            vals = {v for v in (_int_value(_radadd(_rat(6), sig, Fraction_(12 * k, n))) for k in range(-n // 2, n // 2 + 1))
                    if v is not None}
            if not vals:
                return []
            slots.append([(_rat(v), (c, v)) for v in sorted(vals)])
    sig = _rad(1 + 4 * g(-2)) if o == 2 else _rad(Fraction_(1))
    einf = {v for v in (_int_value(_radadd(_rat(6), sig, Fraction_(12 * k, n))) for k in range(-n // 2, n // 2 + 1))
            if v is not None}
    cand = []
    for key, fams in _families(slots).items():
        s = _int_value(key)
        if s is None:
            continue
        for ei in einf:
            t = Fraction_(n * (ei - s), 12)
            if t.denominator == 1 and 0 <= t <= max_degree:
                cand.extend((int(t), f) for f in fams)
    cand.sort(key=lambda t: t[0])
    out = []
    for dd, f in cand[:max_tries]:
        if _Search.expired():
            break
        theta = RF([0])
        for c, e in f:
            theta = theta + RF([Fr(n * e, 12)]) * _lin(c).inv()

        def chain(P, theta=theta):
            Pi = {n: RF([0]) - RF(P), n + 1: RF([0])}
            for i in range(n, -1, -1):
                Pi[i - 1] = (RF([0]) - S * Pi[i].der() + ((Sp * (n - i)) - S * theta) * Pi[i]
                             - S * S * r * Pi[i + 1] * ((n - i) * (i + 1)))
            return Pi
        P = _solve_monic_apply(lambda P_: chain(P_)[-1], dd)
        if P is None:
            continue
        ld = theta + RF(_pder(P), P)
        if all((ld - o_).n for o_ in out):
            out.append(ld)
            if len(out) >= want:
                break
    return out


def _hg_q(l, m, nn, z):
    """Q(z) of the normal form y'' + Q y = 0 of Gauss's equation with exponent differences l, m, nn at 0, 1, oo."""
    return (RF([1 - l * l]) * (_mono(2) * 4).inv() + RF([1 - m * m]) * (_lin(1) * _lin(1) * 4).inv()
            + RF([l * l + m * m - nn * nn - 1]) * (_mono(1) * _lin(1) * 4).inv())


def _compose(q, f):
    """q(f(x)) for rational functions q, f (RF)."""
    def peval(p):
        out = RF([0])
        for c in reversed(p):
            out = out * f + RF([c])
        return out
    return peval(q.n) / peval(q.d)


def _schwarzian(f):
    f1 = f.der()
    f2, f3 = f1.der(), f1.der().der()
    return f3 / f1 - (f2 / f1) * (f2 / f1) * Fraction_(3, 2)


def _klein_pullback(r, poles, o, g, group, max_degree):
    """f (RF) with u'' = r u the pullback of the standard equation of the group by f (Klein's theorem; van Hoeij and
    Weil, "Solving second order linear differential equations with Klein's theorem", ISSAC 2005), and the exponent
    differences (l, m, nn) at 0, 1, oo of that standard equation; None when the invariants are not found. f is a
    product of powers of a semi-invariant S and of its Hessian (degree 0) times a constant lam fixed by r = -Q(f) f'^2 - {f, x}/2,
    verified exactly as an identity of rational functions."""
    n, (ka, kb), diffs = _KLEIN[group]
    lds = _semi_invariants(r, poles, o, g, n, max_degree, want=1)
    if not lds:
        return None
    L = lds[0]
    # the Hessian of the form at a basis of Wronskian 1: Hess = S^2 h, h = n(n-1)(L' + L^2 - n r) - (n-1)^2 L^2
    h = (L.der() + L * L - r * n) * (n * (n - 1)) - L * L * ((n - 1) * (n - 1))
    if h.is_zero():
        return None
    L = L * ka + h.der() / h * kb                         # logarithmic derivative of f / lam
    try:
        poly, polar = _split(L)
    except _NeedField:                                    # over Q or Q(i): rerun over the field of the zeros of h
        raise
    except UnsupportedDomainError:                        # over K: zeros of h outside the field
        return None
    if poly or any(set(parts) != {1} for parts in polar.values()):
        return None                                       # exp(int L) is not rational
    F = RF([1])
    for c, parts in polar.items():
        try:
            e = _real(parts[1])
        except UnsupportedDomainError:
            return None
        if e.denominator != 1:
            return None
        F = F * _lin(c) ** int(e)
    target = RF([0]) - r - _schwarzian(F) * Fraction_(1, 2)          # = Q(lam F) lam^2 F'^2
    F1sq = F.der() * F.der()
    import itertools
    for l, m, nn in set(itertools.permutations(diffs)):
        Q = _hg_q(l, m, nn, None)
        # at a sample point the identity is a polynomial equation in lam
        for x0 in (Fraction_(3, 7), Fraction_(5, 11), Fraction_(-7, 13)):
            try:
                a, b, c_ = _peval(F.n, x0) / _peval(F.d, x0), _peval(F1sq.n, x0) / _peval(F1sq.d, x0), \
                    _peval(target.n, x0) / _peval(target.d, x0)
            except ZeroDivisionError:
                continue
            if a == 0 or b == 0:
                continue
            break
        else:
            continue
        # Q(z) = A/z^2 + B/(z-1)^2 + C/(z(z-1)), lam^2 b Q(lam a) = c_ at the sample point
        A, B, C = Fraction_(1 - l * l, 4), Fraction_(1 - m * m, 4), Fraction_(l * l + m * m - nn * nn - 1, 4)
        # polynomial in lam: b (A (a lam - 1)^2 + B a^2 lam^2 + C a lam (a lam - 1)) - c_ a^2 (a lam - 1)^2 = 0
        p2 = b * (A * a * a + B * a * a + C * a * a) - c_ * a * a * a * a
        p1 = b * (-2 * A * a - C * a) + 2 * c_ * a * a * a
        p0 = b * A - c_ * a * a
        roots = []
        if p2 == 0:
            if p1 != 0:
                roots = [-p0 / p1]
        else:
            sq = _ratsqrt(p1 * p1 - 4 * p2 * p0)          # in the field (Q, or Q(i) for poles at +- i s)
            if sq is not None:
                roots = [(-p1 + sq) / (2 * p2), (-p1 - sq) / (2 * p2)]
        for lam in roots:
            if lam == 0:
                continue
            f = (F * lam).reduced()
            if any(isinstance(v, GQ) and v.im for v in f.n + f.d):
                continue                                  # a non-real pullback: not written out
            if (_compose(Q, f) * f.der() * f.der() - target).reduced().is_zero():
                return f, (l, m, nn)
    return None


def _klein_basis(f, diffs, halfa, x):
    """The two solutions exp(int halfa) (f')^(-1/2) z^((1-l)/2) (1-z)^((1-m)/2) 2F1(a, b; 1-l; z), z = f(x), and the
    one with z^((1+l)/2) 2F1(a+l, b+l; 1+l; z) (Riemann's P-symbol of the standard equation)."""
    from .api import hypergeometric2F1, rational
    l, m, nn = diffs
    q = lambda v: rational(v.numerator, v.denominator)
    z = _rf_expr(f, x)
    a, b = (1 - l - m + nn) / 2, (1 - l - m - nn) / 2
    pre = _exp_int(halfa, x) * _rf_expr(f.der(), x) ** rational(-1, 2) * (1 - z) ** q((1 - m) / 2)
    y1 = pre * z ** q((1 - l) / 2) * hypergeometric2F1(q(a), q(b), q(1 - l), z)
    y2 = pre * z ** q((1 + l) / 2) * hypergeometric2F1(q(a + l), q(b + l), q(1 + l), z)
    return [y1, y2]


# ---------------------------------------------------------------- driver

class KovacicResult:
    """case: 1, 2, 3 or 4 (no Liouvillian solution); basis: two expressions in x (cases 1 and 2), possibly with
    `integral(f, x)`; omega_polynomial: for case 3 the coefficients (expressions in x) of the polynomial of
    degree n in w = y'/y; group: the family of the differential Galois group."""

    def __init__(self, case, basis=None, group=None, omega_polynomial=None, n=None, detail=""):
        self.case, self.basis, self.group = case, basis, group
        self.omega_polynomial, self.n, self.detail = omega_polynomial, n, detail

    def __repr__(self):
        return f"KovacicResult(case={self.case}, group={self.group!r}, basis={self.basis})"


def _timeout(seconds):
    class _Guard:
        def __enter__(self):
            self.ok = threading.current_thread() is threading.main_thread() and hasattr(signal, "setitimer")
            if self.ok:
                def _h(signum, frame):
                    raise TimeoutError
                self.old = signal.signal(signal.SIGALRM, _h)
                signal.setitimer(signal.ITIMER_REAL, seconds)
            return self

        def __exit__(self, *exc):
            if self.ok:
                signal.setitimer(signal.ITIMER_REAL, 0)
                signal.signal(signal.SIGALRM, self.old)
            return False
    return _Guard()


def _try_integrate(f, x, seconds=4):
    """An antiderivative of f without unevaluated integrals, or None (also after `seconds`)."""
    from .calculus import integrate
    try:
        with _timeout(seconds):
            F = integrate(f, x)
    except (UnsupportedDomainError, TimeoutError, ValueError, TypeError, ArithmeticError):
        return None
    return None if "integral" in str(F) or "piecewise" in str(F) else F       # piecewise: valid on part of the line only


def _integral(f, x):
    from .api import function
    return function("integral", 2)(f, x)


def _check(y, a, b, x, W, gW):
    """y'' + a y' + b y = 0 with W' = gW (chain rule) by the exact zero test."""
    from .api import diff, together
    from .calculus import is_zero

    def D(e):
        d = diff(e, x)
        return d + diff(e, W) * gW if gW is not None else d
    y1 = D(y)
    return is_zero(together(D(y1) + a * y1 + b * y), positive=True)


class _NotRational(Exception):
    pass


def _k_const(e):
    """A constant expression (rational or algebraic in the generators of K) as an element of K."""
    key = str(e)
    v = _NFS.const_cache.get(key)
    if v is None:
        try:
            p = e.to_python()
        except (TypeError, ValueError):
            p = None
        if isinstance(p, (int, Fraction_)):
            v = NQ(p)
        else:
            try:
                v = NQ._mk(tuple(_NFS.nf.element(e).coords))
            except (UnsupportedDomainError, TypeError, ValueError) as err:
                raise _NotRational from err
        _NFS.const_cache[key] = v
    return v


def _krf(e, x):
    """An expression rational in x with constants in K as an RF over K (raises _NotRational otherwise)."""
    from .api import free_symbols
    if e == x:
        return RF([0, 1])
    fs = free_symbols(e)
    if not fs:
        return RF([_k_const(e)])
    if fs != {x}:
        raise _NotRational
    if e.kind == "add":
        out = RF([0])
        for t in e.args:
            out = out + _krf(t, x)
        return out
    if e.kind == "mul":
        out = RF([1])
        for t in e.args:
            out = out * _krf(t, x)
        return out
    if e.kind == "pow" and e.args[1].is_number():
        p = e.args[1].to_python()
        if isinstance(p, int):
            return _krf(e.args[0], x) ** p
    raise _NotRational


def _logder(e, x):
    """y'/y as an RF over K for y a product of powers (constant exponents) of rational functions and of exp of
    rational functions; raises _NotRational for other forms."""
    from .api import free_symbols
    if x not in free_symbols(e):
        return RF([0])
    if e.kind == "mul":
        out = RF([0])
        for t in e.args:
            out = out + _logder(t, x)
        return out
    if e.kind == "pow":
        base, p = e.args
        if free_symbols(p):
            raise _NotRational
        return _logder(base, x) * _k_const(p)
    if e.kind == "call" and e.name == "exp":
        try:
            return _krf(e.args[0], x).der()
        except _NotRational:                               # logs and atan from the integrator
            from .api import diff
            return _krf(diff(e.args[0], x), x)
    f = _krf(e, x)
    return f.der() / f


def _check_nf(y, gW, spec, A, B, x):
    """Exact check over K(x) of a solution y of y'' + A y' + B y = 0 (A, B: RF), from the returned expression:
    spec None (y explicit), ("W", y1) for y = y1 W with W' = gW, ("K2", base, K2) for y = base F(kappa W),
    W' = gW, F = exp, cos or sin, kappa^2 = +-K2/4 (both identities below for kappa^2 = K2/4)."""
    def ric(L):
        return L.der() + L * L + A * L + B
    try:
        if gW is None:
            return ric(_logder(y, x)).is_zero()
        if spec[0] == "W":
            L1, Lg = _logder(spec[1], x), _logder(gW, x)
            return ric(L1).is_zero() and (L1 * 2 + Lg + A).is_zero()
        _, base, K2 = spec
        Lb, Lg = _logder(base, x), _logder(gW, x)
        if not (Lb * 2 + Lg + A).is_zero():
            return False
        R = ric(Lb)                                        # must be -(K2/4) gW^2
        if not K2:
            return R.is_zero()
        if R.is_zero() or not (Lg * 2 - R.der() / R).is_zero():
            return False
        # gW^2 = c R with c constant: fix c at one rational point with exact algebraic numbers
        from .algebraic import to_algnum
        from .api import rational, substitute
        for x0 in (Fraction_(3, 7), Fraction_(5, 11), Fraction_(-7, 13), Fraction_(11, 3)):
            try:
                Rv = _peval(R.n, x0) / _peval(R.d, x0)
            except ZeroDivisionError:
                continue
            if not Rv:
                continue
            gv = to_algnum(substitute(gW, {x: rational(x0.numerator, x0.denominator)}))
            lhs = gv.mul(gv).mul(_nf_alg(K2))
            return lhs.equals(_nf_alg(Rv * -4))
        return False
    except (_NotRational, ZeroDivisionError):
        return False


def _run(a, b, x, max_degree, cases):
    from .api import cos, exp, number, rational, sin, sqrt, substitute, symbol, together
    from .calculus import power_expand, simplify_full
    ra, rb = _to_rf(a, x), _to_rf(b, x)
    r = ra * ra * Fraction_(1, 4) + ra.der() * Fraction_(1, 2) - rb
    W = symbol("wsKovW")
    halfa = ra * Fraction_(-1, 2)

    def finish(ys, case, group):
        if Fr is NQ:
            return finish_nf(ys, case, group)
        out = []
        for y, gW, _ in ys:
            y = power_expand(y) if gW is None else y
            if not _check(y, a, b, x, W, gW):
                raise UnsupportedDomainError("kovacic: a computed solution did not verify (internal error)")
            if gW is not None:
                F = _try_integrate(gW, x)
                y = substitute(y, {W: F if F is not None else _integral(gW, x)})
            else:
                try:
                    y = simplify_full(y)
                except TypeError:                      # simplify on powers with complex exponents
                    pass
            out.append(y)
        return KovacicResult(case, out, group)

    def finish_nf(ys, case, group):
        out, shown = [], {}
        for y, gW, spec in ys:
            y0 = y
            if gW is None:
                y = power_expand(y)
            elif spec[0] == "W":                       # the displayed y1 (simplified as shown) is the one checked
                y1 = shown[str(spec[1])] if str(spec[1]) in shown else power_expand(spec[1])
                y, spec = y1 * W, ("W", y1)
            if not _check_nf(y, gW, spec, ra, rb, x):
                raise UnsupportedDomainError("kovacic: a computed solution did not verify (internal error)")
            if gW is not None:
                F = _try_integrate(gW, x, seconds=2)
                y = substitute(y, {W: F if F is not None else _integral(gW, x)})
            else:
                try:
                    ys_ = simplify_full(y)
                    if ys_ != y and _check_nf(ys_, None, None, ra, rb, x):
                        y = ys_                        # the simplified form only when it verifies too
                except TypeError:
                    pass
                shown[str(y0)] = y
            out.append(y)
        return KovacicResult(case, out, group)

    if r.is_zero():
        return finish([(_exp_int(halfa, x) * 1, None, None), (_exp_int(halfa, x) * x, None, None)], 1, "trivial")
    poles = _poles(r)
    e, _ = _at_inf(r, -3)
    o = -e
    g = _ginf(r)
    ords = list(poles.values())
    c1ok = all(m == 1 or m % 2 == 0 for m in ords) and (o > 2 or o % 2 == 0)
    c2ok = any(m == 2 or (m > 2 and m % 2) for m in ords)
    c3ok = bool(ords) and all(m <= 2 for m in ords) and o >= 2
    if 1 in cases and c1ok:
        sols = _case1(r, poles, o, g, max_degree)
        if sols:
            ys = [(_poly_expr(P, x) * _exp_int(wl + halfa, x), None, None) for _, P, wl in sols]
            if len(sols) < 2:
                _, P, wl = sols[0]
                u1 = _poly_expr(P, x) * _exp_int(wl, x)
                y1 = ys[0][0]
                gW = _exp_int(-ra, x) / y1 ** 2
                ys.append((y1 * W, power_expand(simplify_full(gW)), ("W", y1)))
            return finish(ys, 1, "reducible")
    if 2 in cases and c2ok:
        res = _case2(r, poles, o, g, max_degree)
        if res:
            P, f, K2, theta = res
            sP = _poly_expr(P, x) ** rational(1, 2)
            base = sP * _exp_int(theta * Fraction_(1, 2) + halfa, x)
            gW = power_expand(simplify_full(1 / (_poly_expr(P, x) * _exp_int(theta, x))))
            if K2 == 0:
                return finish([(base, None, None), (base * W, gW, ("W", base))], 2, "reducible (K = 0)")
            sp = ("K2", base, K2)
            try:
                k2 = _real(K2)
            except UnsupportedDomainError:
                k2 = None
            if k2 is None:
                kap = sqrt(_c_expr(K2)) / 2
                ys = [(base * exp(kap * W), gW, sp), (base * exp(-kap * W), gW, sp)]
            elif k2 > 0:
                kap = sqrt(rational(k2.numerator, k2.denominator)) / 2
                ys = [(base * exp(kap * W), gW, sp), (base * exp(-kap * W), gW, sp)]
            else:
                kap = sqrt(rational(-k2.numerator, k2.denominator)) / 2
                ys = [(base * cos(kap * W), gW, sp), (base * sin(kap * W), gW, sp)]
            return finish(ys, 2, "imprimitive (dihedral)")
    if 3 in cases and c3ok:
        res = _case3(r, poles, o, g, max_degree)
        if res:
            n, Pp, coeffs = res
            grp = {4: "tetrahedral", 6: "octahedral", 12: "icosahedral"}[n]
            omega = [_rf_expr(c, x) for c in coeffs]
            kl = _klein_pullback(r, poles, o, g, grp, max_degree)
            if kl is not None:
                return KovacicResult(3, _klein_basis(kl[0], kl[1], halfa, x), grp, omega, n,
                                     f"{grp} Galois group: Klein pullback z = {_rf_expr(kl[0], x)} of Gauss's equation")
            return KovacicResult(3, None, grp, omega, n,
                                 f"w = y'/y is a root of a polynomial of degree {n} ({grp} Galois group)")
    if not _Search.complete:
        raise UnsupportedDomainError("kovacic: no Liouvillian solution found, but the search was cut off (degree "
                                     f"cap {max_degree}, candidate or time budget, or irrational exponents): not a proof")
    return KovacicResult(4, None, None, detail="no Liouvillian solution")


def _realify(basis):
    """Real solutions from a complex-conjugate pair y1, y2 (exp(+- i x ...)): (y1 + y2)/2, (y1 - y2)/(2 i)."""
    from .api import I
    from .calculus import simplify_full
    from .trig import exp_to_trig
    if len(basis) != 2 or not any("I" in str(b) for b in basis):
        return basis
    y1, y2 = basis
    try:
        re = simplify_full(exp_to_trig((y1 + y2) / 2), True)
        im = simplify_full(exp_to_trig((y1 - y2) / (2 * I)), True)
    except Exception:  # noqa: BLE001 - keep the complex pair
        return basis
    if re == 0 or im == 0 or "I" in str(re) or "I" in str(im):
        return basis
    return [re, im]


def kovacic(a, b, x, max_degree: int = 150, cases=(1, 2, 3), budget: float = 20.0) -> KovacicResult:
    """Liouvillian solutions of y'' + a y' + b y = 0 (a, b rational functions of x over Q). Returns a
    KovacicResult; computes over Q, over Q(i) when the equation needs i (oscillating solutions, poles at
    +- i s), giving real bases, and over a number field (the splitting field of the poles, extended by the square
    roots needed) when poles are irrational algebraic numbers."""
    from .api import _as_expr, together
    a, b = (together(_as_expr(v)) for v in (a, b))
    _Search.reset(budget)
    try:
        return _run(a, b, x, max_degree, cases)
    except _NeedGaussian:
        pass
    except _NeedField as need:
        return _run_nf(a, b, x, max_degree, cases, need)
    g = globals()
    old = g["Fr"]
    g["Fr"] = GQ
    _Search.complete = True                               # a fresh search (the deadline is kept)
    try:
        res = _run(a, b, x, max_degree, cases)
    except _NeedField as need:
        res = need
    finally:
        g["Fr"] = old
    if isinstance(res, _NeedField):
        return _run_nf(a, b, x, max_degree, cases, res)
    if res.basis and not any("integral" in str(v) for v in res.basis):
        res.basis = _realify(res.basis)
    return res


_MAX_FIELD_DEGREE = 16


def _nf_install(polys, algs):
    """Set up K: the splitting field of the factors of degree > 1 over Q of `polys` (expressions in wsKovZ),
    extended by the AlgNums `algs`; the roots of every factor become the known poles (_NFS.poles, _NFS.groups)."""
    from ._core import AlgNum
    from .api import coefficients, factor, symbol
    from .numberfield import NumberField, splitting_field
    z = symbol("wsKovZ")
    facs = []
    for p in polys:
        f = factor(p)
        for fac in (f.args if f.kind == "mul" else [f]):
            if fac.kind == "pow" and fac.args[1].is_number():
                fac = fac.args[0]
            if fac.is_number():
                continue
            cs = coefficients(fac, z)
            q = [Fraction_(cs[k].to_python()) if k in cs else Fraction_(0) for k in range(max(cs) + 1)]
            q = [c / q[-1] for c in q]
            if q not in facs:
                facs.append(q)
    nonlin = [q for q in facs if len(q) > 2]
    K = None
    if nonlin:
        prod = 1
        for q in nonlin:
            prod = prod * _poly_expr(q, z)
        K = splitting_field(prod, z, max_degree=_MAX_FIELD_DEGREE)
    extra = []
    for al in algs:
        if al.is_rational():
            continue
        if K is not None:
            try:
                K.element(al)
                continue                                  # already in the field
            except UnsupportedDomainError:
                pass
        extra.append(al)
    if extra or K is None:
        K = NumberField((list(K.generators) if K is not None else []) + extra)
    if K.degree > _MAX_FIELD_DEGREE:
        raise UnsupportedDomainError(f"kovacic: the number field of the poles has degree > {_MAX_FIELD_DEGREE}")
    _NFS.nf, _NFS.F = K, K._F
    _NFS.zeros = (Fraction_(0),) * (K.degree - 1)
    _NFS.expr_cache, _NFS.const_cache, _NFS.sqrt_cache = {}, {}, {}
    _NFS.poles, _NFS.groups = [], []
    for q in facs:
        if len(q) == 2:
            roots = [NQ(-q[0])]
        else:
            den = 1
            for c in q:
                den = den * c.denominator // _gcd(den, c.denominator)
            roots = [NQ._mk(tuple(K.element(al).coords)) for al in AlgNum.all_roots([str(int(c * den)) for c in q])]
        _NFS.poles.extend(roots)
        _NFS.groups.append((q, roots))


def _run_nf(a, b, x, max_degree, cases, need):
    """The run over a number field K (Fr = NQ); grows K when a square root outside it is needed."""
    from .api import symbol
    z = symbol("wsKovZ")
    ra, rb = _to_rf(a, x), _to_rf(b, x)                 # over Q here
    r = ra * ra * Fraction_(1, 4) + ra.der() * Fraction_(1, 2) - rb
    polys = [_poly_expr(p.d, z) for p in (r, ra, rb) if len(p.d) > 1] + need.polys
    algs = list(need.algs)
    g = globals()
    for _ in range(6):
        _nf_install(polys, algs)
        old = g["Fr"]
        g["Fr"] = NQ
        _Search.complete = True
        try:
            res = _run(a, b, x, max_degree, cases)
        except _NeedField as more:
            polys += more.polys
            algs += [al for al in more.algs if not any(al.equals(b_) for b_ in algs)]
            continue
        finally:
            g["Fr"] = old
        if res.basis and not any("integral" in str(v) for v in res.basis):
            res.basis = _realify(res.basis)
        return res
    raise UnsupportedDomainError("kovacic: the number field kept growing (too many square roots needed)")


def kovacic_try(b1, c1, x, **kw):
    """(basis, error) for dsolve: basis is [y1, y2] (every solution verified, integrals by the chain rule) or None
    when the coefficients are not rational functions over Q or Kovacic's algorithm finds nothing; error is the
    UnsupportedDomainError that explains why (no Liouvillian solution, case 3, irrational poles) or None."""
    from .api import _as_expr, free_symbols
    b1, c1 = _as_expr(b1), _as_expr(c1)
    if any(s != x for s in free_symbols(b1) | free_symbols(c1)):
        return None, None
    try:
        res = kovacic(b1, c1, x, **kw)
    except UnsupportedDomainError as err:
        return None, err
    except (TypeError, ValueError, KeyError, StopIteration):
        return None, None
    if res.case == 4:
        return None, UnsupportedDomainError(
            "dsolve: Kovacic's algorithm proves that there is no Liouvillian solution (case 4: no solution in "
            "terms of exponentials, integrals and algebraic functions)")
    if res.case == 3 and res.basis:
        return res.basis, None                            # 2F1 of Klein's pullback (checked in dsolve)
    if res.case == 3:
        return None, UnsupportedDomainError(
            f"dsolve: Liouvillian solutions exist but are algebraic of degree {res.n} (Kovacic case 3, "
            f"{res.group} Galois group)")
    return res.basis, None


def prefer_elementary(basis, b1, c1, x):
    """The Kovacic basis in place of a Bessel basis when the order is a half-integer (elementary solutions)."""
    kb, _ = kovacic_try(b1, c1, x)
    if kb is None or any("integral" in str(v) or "piecewise" in str(v) for v in kb):
        return basis
    VERIFIED.set(True)
    return kb
