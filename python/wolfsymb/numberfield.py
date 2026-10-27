"""Number fields and factoring over algebraic extensions (core plan C1c).

>>> from wolfsymb import parse, symbol
>>> from wolfsymb.numberfield import factor_over, primitive_element
>>> factor_over(parse("x^4 + 1"), parse("sqrt(2)"))
(x^2 - sqrt(2) * x + 1) * (x^2 + sqrt(2) * x + 1)
>>> primitive_element([parse("sqrt(2)"), parse("sqrt(3)")]).minimal_polynomial
x^4 - 10 * x^2 + 1

**Fields.** ``number_field(alpha)`` (or a list of algebraic numbers) is the field Q(alpha) as a *primitive element*
theta with its minimal polynomial ``h`` of degree ``d``; an element is a vector of d rational coordinates in the basis
1, theta, ..., theta^(d-1) (arithmetic reduces modulo ``h``). The generators given by the user are kept, each as a
polynomial in theta, so results print in the user's generators (a polynomial in ``sqrt(2)``, ``sqrt(3)``, ``I``, a
``root``) and not in the unreadable powers of theta. The exact check of every primitive element uses FLINT's ``qqbar``.

**Primitive element.** For a list a_1, ..., a_k the element is theta = a_1 + c_2 a_2 + ... with small integers c_i,
chosen so that the gcd over Q(theta) of m_a(theta - c y) and m_b(y) is linear (it then equals y - b), which also gives
each a_i as a polynomial in theta, exactly.

**Trager's algorithm.** To factor f over K = Q(alpha): make f square-free, find an integer s such that the norm
N(x) = Res_t(h(t), f(x - s t)) is square-free, factor N over Q (FLINT), and take g_i = gcd_K(f(x - s alpha), N_i(x)),
shifted back by s alpha. The gcd over K[x_1, ..., x_n] is the primitive polynomial remainder sequence, recursive in the
variables, with arithmetic in K reduced modulo h; so the multivariate case (``x^2 - 2 y^2`` over ``sqrt(2)``) is the same
code, with the first variable as the main one for the shift and the norm computed as a resultant in the new variable.

The factors are returned normalised to coordinates in Z (content one) with a K constant in front, and
:func:`splitting_field` adjoins roots of the non-linear irreducible factors until the polynomial splits (field degree
at most 24).

**Algorithms and credit** (reimplemented from the papers; no GPL code was consulted).
B. M. Trager, "Algebraic factoring and rational function integration", SYMSAC 1976 (norm, square-free shift,
factor over Q, gcd over K); R. Loos, "Computing in algebraic extensions", in Computer Algebra: Symbolic and
Algebraic Computation, Springer 1983 (primitive element by the resultant/gcd construction with small integer
multipliers); the element arithmetic and the Euclidean gcd in K[x] run on FLINT's ``nf_elem`` (the former Antic
library by W. Hart and others, bindings/numberfield.cpp), the norm and the factorisation over Q on FLINT/the kernel.
Complexity: for degree n and field degree d the norm has degree nd, so one factorisation over Q of degree nd plus one
gcd in K[x] per irreducible factor of the norm; the gcd is the classical Euclidean algorithm, O(n^2) field operations per gcd. Not used
(possible follow-ups): the modular gcd over number fields of A. Encarnacion, JSC 1995 / Langemyr-McCallum 1989, and
the relative van Hoeij factorisation of K. Belabas, JSC 2004, which pay off for fields and polynomials of high degree.
"""

from __future__ import annotations

import itertools
from fractions import Fraction as Fr
from math import gcd as _igcd

from . import _core, api
from .errors import UnsupportedDomainError, UsageError

AlgNum = _core.AlgNum
_NATIVE_GCD = getattr(_core, "nf_poly_gcd", None)   # monic gcd in K[x] on FLINT nf_elem (bindings/numberfield.cpp)

__all__ = ["NumberField", "NFElement", "number_field", "primitive_element", "factor_over", "splitting_field",
           "SCRIPT_FUNCTIONS"]

_MAX_SPLIT_DEGREE = 24


# ------------------------------------------------------------------------------------------------ Q[t] lists

def _trim_q(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def _qdivmod(a, b):
    a = list(a)
    q = [Fr(0)] * max(len(a) - len(b) + 1, 0)
    while len(a) >= len(b) and a:
        c = a[-1] / b[-1]
        k = len(a) - len(b)
        q[k] = c
        for i, bi in enumerate(b):
            a[k + i] -= c * bi
        a.pop()
        _trim_q(a)
    return q, a


def _qmul(a, b):
    if not a or not b:
        return []
    r = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


class _Field:
    """Q[t]/(h), h monic irreducible of degree d; elements are tuples of d Fractions."""

    def __init__(self, h):
        h = [Fr(c) for c in h]
        h = [c / h[-1] for c in h]
        self.h = h
        self.d = len(h) - 1
        self.zero = (Fr(0),) * self.d
        self.one = (Fr(1),) + (Fr(0),) * (self.d - 1)
        self.gen = (-h[0],) if self.d == 1 else (Fr(0), Fr(1)) + (Fr(0),) * (self.d - 2)

    def conv(self, q):
        return (Fr(q),) + (Fr(0),) * (self.d - 1)

    def is_zero(self, a):
        return not any(a)

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def sub(self, a, b):
        return tuple(x - y for x, y in zip(a, b))

    def neg(self, a):
        return tuple(-x for x in a)

    def scale(self, a, c):
        return tuple(x * c for x in a)

    def mul(self, a, b):
        d = self.d
        if d == 1:
            return (a[0] * b[0],)
        r = [Fr(0)] * (2 * d - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        r[i + j] += x * y
        h = self.h
        for k in range(2 * d - 2, d - 1, -1):
            c = r[k]
            if c:
                for j in range(d):
                    r[k - d + j] -= c * h[j]
        return tuple(r[:d])

    def inv(self, a):
        if self.d == 1:
            return (1 / a[0],)
        # extended Euclid in Q[t] on (h, a)
        r0, r1 = list(self.h), _trim_q(list(a))
        s0, s1 = [], [Fr(1)]
        while r1:
            q, r = _qdivmod(r0, r1)
            r0, r1 = r1, r
            qs = _qmul(q, s1)
            n = max(len(s0), len(qs))
            s = [(s0[i] if i < len(s0) else 0) - (qs[i] if i < len(qs) else 0) for i in range(n)]
            s0, s1 = s1, _trim_q(s)
        # r0 is a nonzero constant, s0 * a = r0 (mod h)
        c = r0[0]
        out = [x / c for x in s0] + [Fr(0)] * self.d
        return tuple(out[:self.d])

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def power(self, a, k):
        r = self.one
        while k:
            if k & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            k >>= 1
        return r


# ------------------------------------------------------------------------------------------------ K[x1..xn]

class _Ops:
    """Polynomials in nv variables over the field F as dicts {exponent tuple: element}."""

    def __init__(self, F, nv):
        self.F, self.nv = F, nv
        self.z = (0,) * nv

    def const(self, c):
        return {} if self.F.is_zero(c) else {self.z: c}

    def add(self, f, g):
        F = self.F
        r = dict(f)
        for e, c in g.items():
            if e in r:
                s = F.add(r[e], c)
                if F.is_zero(s):
                    del r[e]
                else:
                    r[e] = s
            else:
                r[e] = c
        return r

    def sub(self, f, g):
        F = self.F
        r = dict(f)
        for e, c in g.items():
            if e in r:
                s = F.sub(r[e], c)
                if F.is_zero(s):
                    del r[e]
                else:
                    r[e] = s
            else:
                r[e] = F.neg(c)
        return r

    def mul(self, f, g):
        F = self.F
        r: dict = {}
        for e1, c1 in f.items():
            for e2, c2 in g.items():
                e = tuple(a + b for a, b in zip(e1, e2))
                p = F.mul(c1, c2)
                if e in r:
                    r[e] = F.add(r[e], p)
                else:
                    r[e] = p
        return {e: c for e, c in r.items() if not F.is_zero(c)}

    def scale(self, f, c):
        F = self.F
        if F.is_zero(c):
            return {}
        return {e: F.mul(v, c) for e, v in f.items()}

    def mul_term(self, f, e0, c):
        F = self.F
        return {tuple(a + b for a, b in zip(e, e0)): F.mul(v, c) for e, v in f.items()}

    def lead(self, f):
        e = max(f)
        return e, f[e]

    def divexact(self, a, b):
        """a / b when b divides a, else None (lexicographic long division)."""
        F = self.F
        lb, cb = self.lead(b)
        icb = F.inv(cb)
        q: dict = {}
        r = dict(a)
        while r:
            lr, cr = self.lead(r)
            if any(x < y for x, y in zip(lr, lb)):
                return None
            e = tuple(x - y for x, y in zip(lr, lb))
            c = F.mul(cr, icb)
            q[e] = c
            r = self.sub(r, self.mul_term(b, e, c))
        return q

    def deriv(self, f, v):
        F = self.F
        r = {}
        for e, c in f.items():
            if e[v]:
                e2 = e[:v] + (e[v] - 1,) + e[v + 1:]
                r[e2] = F.scale(c, e[v])
        return r

    def degree(self, f, v):
        return max((e[v] for e in f), default=-1)

    def coeffs_in(self, f, v):
        out: dict = {}
        for e, c in f.items():
            out.setdefault(e[v], {})[e[:v] + (0,) + e[v + 1:]] = c
        return out

    def from_coeffs(self, cs, v):
        r: dict = {}
        for k, p in cs.items():
            for e, c in p.items():
                r[e[:v] + (k,) + e[v + 1:]] = c
        return r

    def monic(self, f):
        e, c = self.lead(f)
        return self.scale(f, self.F.inv(c))

    # ---- gcd

    def gcd(self, f, g, v=0):
        F = self.F
        if not f:
            return g
        if not g:
            return f
        if v >= self.nv:
            return {self.z: F.one}
        if v == self.nv - 1:
            return self._gcd_uni(f, g, v)
        cf, cg = self.coeffs_in(f, v), self.coeffs_in(g, v)
        contf = self._content(cf, v + 1)
        contg = self._content(cg, v + 1)
        cont = self.gcd(contf, contg, v + 1)
        a = self.divexact(f, contf)
        b = self.divexact(g, contg)
        if self.degree(a, v) < self.degree(b, v):
            a, b = b, a
        while b and self.degree(b, v) > 0:
            r = self._prem(a, b, v)
            a = b
            b = self._pp(r, v) if r else {}
        pp = a if not b else {self.z: F.one}
        return self.mul(cont, pp)

    def _content(self, cs, v):
        out = None
        for p in cs.values():
            out = p if out is None else self.gcd(out, p, v)
        return out

    def _pp(self, f, v):
        cont = self._content(self.coeffs_in(f, v), v + 1)
        return self.divexact(f, cont)

    def _prem(self, a, b, v):
        db = self.degree(b, v)
        cb = self.coeffs_in(b, v)
        lcb = cb[db]
        r = a
        while r and self.degree(r, v) >= db:
            cr = self.coeffs_in(r, v)
            k = self.degree(r, v)
            lcr = cr[k]
            xk = tuple(k - db if i == v else 0 for i in range(self.nv))
            r = self.sub(self.mul(lcb, r), self.mul(self.mul_term(b, xk, self.F.one), lcr))
        return r

    def _gcd_uni(self, f, g, v):
        F = self.F

        def dense(p):
            d = self.degree(p, v)
            out = [F.zero] * (d + 1)
            for e, c in p.items():
                out[e[v]] = c
            return out

        def undense(cs):
            return {tuple(k if i == v else 0 for i in range(self.nv)): c for k, c in enumerate(cs) if not F.is_zero(c)}

        a, b = dense(f), dense(g)
        if F.d > 1 and _NATIVE_GCD is not None:
            sc = lambda c: [f"{x.numerator}/{x.denominator}" for x in c]
            r = _NATIVE_GCD(sc(F.h), [sc(c) for c in a], [sc(c) for c in b])
            out = [tuple(Fr(t) for t in c) for c in r]
            return undense(out)
        while b:
            # a mod b
            a = list(a)
            lb_inv = F.inv(b[-1])
            while len(a) >= len(b) and a:
                c = F.mul(a[-1], lb_inv)
                k = len(a) - len(b)
                if not F.is_zero(c):
                    for i, bi in enumerate(b):
                        a[k + i] = F.sub(a[k + i], F.mul(c, bi))
                a.pop()
                while a and F.is_zero(a[-1]):
                    a.pop()
            a, b = b, a
        return self.monic(undense(a))

    def shift(self, f, v, delta):
        """f(x_v -> x_v + delta)."""
        F = self.F
        if F.is_zero(delta):
            return f
        maxk = self.degree(f, v)
        pw = [F.one]
        for _ in range(maxk):
            pw.append(F.mul(pw[-1], delta))
        r: dict = {}
        for e, c in f.items():
            k = e[v]
            binom = 1
            for j in range(k + 1):
                e2 = e[:v] + (k - j,) + e[v + 1:]
                term = F.scale(F.mul(c, pw[j]), binom)
                if e2 in r:
                    r[e2] = F.add(r[e2], term)
                else:
                    r[e2] = term
                binom = binom * (k - j) // (j + 1)
        return {e: c for e, c in r.items() if not F.is_zero(c)}


# ------------------------------------------------------------------------------------------------ helpers (Expr <-> data)

def _fr(e) -> Fr:
    v = e.to_python() if hasattr(e, "to_python") else e
    return Fr(v)


def _as_expr(e):
    return api._as_expr(e)


def _alg(e):
    from .algebraic import to_algnum
    if isinstance(e, AlgNum):
        return e
    return to_algnum(e)


def _alg_expr(a):
    from .algebraic import from_algnum
    return from_algnum(a)


def _int_list(a):
    return [int(c) for c in a.minimal_polynomial()]


def _lc_den(cs):
    d = 1
    for c in cs:
        d = d * c.denominator // _igcd(d, c.denominator)
    return d


def _qdict_from_expr(e, names):
    """{exponent tuple: Fraction} of a polynomial with rational coefficients in the symbols ``names``."""
    e = api.expand(_as_expr(e))
    terms = e.args if e.kind == "add" else [e]
    out: dict = {}
    idx = {n: i for i, n in enumerate(names)}
    for t in terms:
        c = Fr(1)
        ex = [0] * len(names)
        for f in (t.args if t.kind == "mul" else [t]):
            if f.kind == "number":
                c *= _fr(f)
            elif f.is_symbol():
                ex[idx[f.name]] += 1
            elif f.kind == "pow" and f.args[0].is_symbol() and f.args[1].kind == "number":
                ex[idx[f.args[0].name]] += int(_fr(f.args[1]))
            else:
                raise UnsupportedDomainError(f"not a polynomial with rational coefficients: {t}")
        key = tuple(ex)
        out[key] = out.get(key, 0) + c
    return {k: v for k, v in out.items() if v != 0}


def _factor_q_parts(e):
    """(constant, [(factor Expr, multiplicity)]) of the full factorisation over Q."""
    full = api.factor(e)
    const = Fr(1)
    parts = []
    for t in (full.args if full.kind == "mul" else [full]):
        base, k = (t.args[0], int(_fr(t.args[1]))) if t.kind == "pow" else (t, 1)
        if base.kind == "number":
            const *= _fr(base) ** k
        else:
            parts.append((base, k))
    return const, parts


def _unique_name(base, names):
    n = base
    while n in names:
        n += "_"
    return n


def _qpoly_str(d, names, tname=None):
    """Text of a dict polynomial whose coefficients are Fractions or K elements (tuples, in t)."""
    terms = []
    for e, c in d.items():
        mon = "*".join(f"{n}^{k}" if k != 1 else n for n, k in zip(names, e) if k)
        if isinstance(c, tuple):
            for j, a in enumerate(c):
                if a:
                    tp = "" if j == 0 else (tname if j == 1 else f"{tname}^{j}")
                    parts = [f"({a.numerator}/{a.denominator})"] + [p for p in (tp, mon) if p]
                    terms.append("*".join(parts))
        else:
            parts = [f"({c.numerator}/{c.denominator})"] + ([mon] if mon else [])
            terms.append("*".join(parts))
    return " + ".join(terms) if terms else "0"


# ------------------------------------------------------------------------------------------------ primitive element

def _field_of(alg):
    return _Field([Fr(c) for c in _int_list(alg)])


def _embed_q(ops, qd):
    F = ops.F
    return {e: F.conv(c) for e, c in qd.items()}


def _theta_poly_eval(F, coords, x):
    """Horner evaluation of sum coords[j] x^j with x in F."""
    acc = F.zero
    for c in reversed(coords):
        acc = F.add(F.mul(acc, x), F.conv(c))
    return acc


class PrimitiveElement:
    """theta, its minimal polynomial, and the given algebraic numbers as polynomials in theta."""

    def __init__(self, theta_alg, coefs, gens, reps):
        self.theta_alg = theta_alg
        self.coefficients = coefs      # integers c_i with theta = sum c_i a_i
        self.generators = gens         # Expr (user's) or AlgNum
        self.reps = reps               # coordinate tuples (Fractions) of each a_i in 1, theta, ...
        self.poly = _int_list(theta_alg)

    @property
    def degree(self):
        return len(self.poly) - 1

    @property
    def theta(self):
        e = api.number(0)
        for c, g in zip(self.coefficients, self.generators):
            e = e + c * (g if not isinstance(g, AlgNum) else _alg_expr(g))
        return e

    def minimal_polynomial_in(self, x):
        x = _as_expr(x)
        e = api.number(0)
        for k, c in enumerate(self.poly):
            e = e + c * x**k
        return e

    @property
    def minimal_polynomial(self):
        return self.minimal_polynomial_in(api.symbol("x"))

    @property
    def expressions(self):
        """Each generator as a polynomial in the symbol x standing for theta."""
        x = api.symbol("x")
        out = []
        for r in self.reps:
            e = api.number(0)
            for k, c in enumerate(r):
                if c:
                    e = e + api.rational(c.numerator, c.denominator) * x**k
            out.append(e)
        return out

    def verify(self):
        for g, r in zip(self.generators, self.reps):
            val = self.theta_alg.evaluate_rational_poly([(str(c.numerator), str(c.denominator)) for c in r])
            if not val.equals(_alg(g)):
                return False
        return True


def primitive_element(generators) -> PrimitiveElement:
    """A primitive element theta of Q(a_1, ..., a_k) with the minimal polynomial of theta and each a_i as a
    polynomial in theta (exact, checked with qqbar). Rational entries are allowed and ignored."""
    gens = [g if isinstance(g, AlgNum) else _as_expr(g) for g in generators]
    algs = [_alg(g) for g in gens]
    irr = [i for i, a in enumerate(algs) if not a.is_rational()]
    if not irr:
        raise UsageError("primitive_element: need at least one irrational algebraic number")
    i0 = irr[0]
    theta = algs[i0]
    coefs = {i0: 1}
    F = _field_of(theta)
    cur = {i0: (Fr(0), Fr(1)) + (Fr(0),) * (F.d - 2) if F.d > 1 else (-F.h[0],)}   # coordinates in the current theta
    cur[i0] = F.gen
    for i in irr[1:]:
        b = algs[i]
        ma = [Fr(c) for c in _int_list(theta)]
        mb = [Fr(c) for c in _int_list(b)]
        for c in range(1, 200):
            th2 = theta.add(b.mul(AlgNum.integer(c)))
            F2 = _field_of(th2)
            ops = _Ops(F2, 1)
            # P(y) = m_a(t - c y) over Q(th2), with t the generator
            lin = {(0,): F2.gen, (1,): F2.conv(-c)}
            P: dict = {}
            powk = {(0,): F2.one}
            for k, mk in enumerate(ma):
                if mk:
                    P = ops.add(P, ops.scale(powk, F2.conv(mk)))
                powk = ops.mul(powk, lin)
            Q = {(k,): F2.conv(m) for k, m in enumerate(mb) if m}
            g = ops.gcd(P, Q)
            if ops.degree(g, 0) == 1:
                g1, g0 = g[(1,)], g.get((0,), F2.zero)
                bval = F2.neg(F2.div(g0, g1))             # b as an element of Q(th2)
                aval = F2.sub(F2.gen, F2.scale(bval, c))  # old theta
                new = {}
                for j, coords in cur.items():
                    new[j] = _theta_poly_eval(F2, coords, aval)
                new[i] = bval
                cur, theta, F = new, th2, F2
                for j in coefs:
                    pass
                coefs[i] = c
                break
        else:
            raise UnsupportedDomainError("primitive_element: no primitive element found")
    reps = []
    for i, a in enumerate(algs):
        if i in cur:
            reps.append(cur[i])
        else:
            n, d = a.rational_value()
            reps.append(F.conv(Fr(int(n), int(d))))
    cvec = [coefs.get(i, 0) for i in range(len(gens))]
    pe = PrimitiveElement(theta, cvec, gens, reps)
    if not pe.verify():
        raise UnsupportedDomainError("primitive_element: internal check failed")
    return pe


# ------------------------------------------------------------------------------------------------ number field

class NumberField:
    """The field Q(a_1, ..., a_k) as Q[t]/(h) with the generators kept for printing."""

    def __init__(self, generators):
        if isinstance(generators, (list, tuple)):
            gens = list(generators)
        else:
            gens = [generators]
        gens = [g if isinstance(g, AlgNum) else _as_expr(g) for g in gens]
        gens = [g for g in gens if not _alg(g).is_rational()]
        self.generators = gens
        if not gens:
            self._F = _Field([0, 1])
            self.pe = None
            self.theta_alg = AlgNum.integer(0)
            self._basis = None
            return
        self.pe = primitive_element(gens)
        self.theta_alg = self.pe.theta_alg
        self._F = _field_of(self.theta_alg)
        self._basis = None

    # ---- data
    @property
    def degree(self) -> int:
        return self._F.d

    @property
    def theta(self):
        return self.pe.theta if self.pe else api.number(0)

    @property
    def primitive_element(self):
        return self.pe

    def minimal_polynomial(self, x=None):
        x = _as_expr(x) if x is not None else api.symbol("x")
        e = api.number(0)
        for k, c in enumerate(self._F.h):
            e = e + api.rational(c.numerator, c.denominator) * x**k
        return e

    def embedding(self):
        """The exact algebraic number (qqbar) that theta is mapped to by the chosen embedding."""
        return self.theta_alg

    def __repr__(self):
        return f"NumberField({', '.join(str(g) for g in self.generators)}; degree {self.degree})"

    # ---- elements
    def element(self, value) -> "NFElement":
        F = self._F
        if isinstance(value, NFElement):
            return value
        if isinstance(value, (int, Fr)):
            return NFElement(self, F.conv(value))
        if isinstance(value, (tuple, list)):
            return NFElement(self, tuple(Fr(c) for c in value))
        v = value if isinstance(value, AlgNum) else _alg(_as_expr(value))
        return NFElement(self, self._coordinates(v))

    @property
    def gen(self) -> "NFElement":
        return NFElement(self, self._F.gen)

    def _coordinates(self, a):
        """Coordinates of the algebraic number a (which must lie in the field) in the basis of theta."""
        F = self._F
        if a.is_rational():
            n, d = a.rational_value()
            return F.conv(Fr(int(n), int(d)))
        if self.pe is not None:
            for g, r in zip(self.pe.generators, self.pe.reps):
                if _alg(g).equals(a):
                    return r
        ma = [Fr(c) for c in _int_list(a)]
        ops = _Ops(F, 1)
        P = {(k,): F.conv(m) for k, m in enumerate(ma) if m}
        for cand in _split_irreducible(self, ops, P, 1):
            if ops.degree(cand, 0) == 1:
                g1, g0 = cand[(1,)], cand.get((0,), F.zero)
                el = F.neg(F.div(g0, g1))
                if self._eval_alg(el).equals(a):
                    return el
        raise UnsupportedDomainError("the algebraic number does not lie in the number field")

    def _eval_alg(self, coords):
        return self.theta_alg.evaluate_rational_poly([(str(c.numerator), str(c.denominator)) for c in coords])

    # ---- Expr conversion in the user's generators
    def _build_basis(self):
        F = self._F
        d = F.d
        if self.pe is None:
            self._basis = ([()], [[Fr(1)]])
            return
        gens = self.pe.generators
        reps = self.pe.reps
        irr = [i for i, g in enumerate(gens) if not _alg(g).is_rational()]
        degs = [len(_int_list(_alg(gens[i]))) - 1 for i in irr]
        pow_cache = {}

        def gpow(j, k):
            key = (j, k)
            if key not in pow_cache:
                pow_cache[key] = F.one if k == 0 else F.mul(gpow(j, k - 1), reps[irr[j]])
            return pow_cache[key]

        cands = sorted(itertools.product(*[range(dg) for dg in degs]), key=lambda e: (sum(e), e))
        rows, picked, red = [], [], []   # echelon reduction over Q
        for e in cands:
            v = F.one
            for j, k in enumerate(e):
                if k:
                    v = F.mul(v, gpow(j, k))
            w = list(v)
            for (piv, rv) in red:
                if w[piv]:
                    f = w[piv] / rv[piv]
                    w = [a - f * b for a, b in zip(w, rv)]
            piv = next((i for i, a in enumerate(w) if a), None)
            if piv is not None:
                red.append((piv, w))
                picked.append((e, list(v)))
                if len(picked) == d:
                    break
        # solve  sum_e coef_e * v_e = theta^j  for each j: invert the matrix whose rows are v_e
        M = [row for _, row in picked]
        n = len(M)
        A = [list(M[i]) + [Fr(int(i == j)) for j in range(n)] for i in range(n)]
        for c in range(n):
            p = next(r for r in range(c, n) if A[r][c])
            A[c], A[p] = A[p], A[c]
            iv = 1 / A[c][c]
            A[c] = [a * iv for a in A[c]]
            for r in range(n):
                if r != c and A[r][c]:
                    f = A[r][c]
                    A[r] = [a - f * b for a, b in zip(A[r], A[c])]
        inv = [row[n:] for row in A]         # coordinates: theta^j = sum_i inv[j][i] * v_i
        self._basis = ([e for e, _ in picked], inv, irr)

    def to_expr(self, coords):
        """The element as an expression in the user's generators."""
        F = self._F
        if self._basis is None:
            self._build_basis()
        if self.pe is None:
            return api.rational(coords[0].numerator, coords[0].denominator)
        exps, inv, irr = self._basis
        # coords in theta basis -> coefficients on the product basis: sum_j coords[j] * inv[j]
        coef = [Fr(0)] * len(exps)
        for j, cj in enumerate(coords):
            if cj:
                for i, v in enumerate(inv[j]):
                    if v:
                        coef[i] += cj * v
        out = api.number(0)
        for e, c in zip(exps, coef):
            if not c:
                continue
            term = api.rational(c.numerator, c.denominator)
            for j, k in enumerate(e):
                if k:
                    g = self.pe.generators[irr[j]]
                    g = g if not isinstance(g, AlgNum) else _alg_expr(g)
                    term = term * g**k
            out = out + term
        return api.expand(out) if out.kind != "number" else out

    # ---- factoring
    def factor(self, p, variables=None):
        return factor_over(p, self.generators, variables=variables, field=self)


class NFElement:
    """An element of a number field (coordinates in 1, theta, ..., theta^(d-1))."""

    __slots__ = ("field", "coords")

    def __init__(self, field, coords):
        self.field, self.coords = field, tuple(coords)

    def _o(self, other):
        return other if isinstance(other, NFElement) else self.field.element(other)

    def __add__(self, o):
        return NFElement(self.field, self.field._F.add(self.coords, self._o(o).coords))

    __radd__ = __add__

    def __sub__(self, o):
        return NFElement(self.field, self.field._F.sub(self.coords, self._o(o).coords))

    def __rsub__(self, o):
        return self._o(o) - self

    def __neg__(self):
        return NFElement(self.field, self.field._F.neg(self.coords))

    def __mul__(self, o):
        return NFElement(self.field, self.field._F.mul(self.coords, self._o(o).coords))

    __rmul__ = __mul__

    def inverse(self):
        if self.is_zero():
            raise ZeroDivisionError("zero has no inverse")
        return NFElement(self.field, self.field._F.inv(self.coords))

    def __truediv__(self, o):
        return self * self._o(o).inverse()

    def __rtruediv__(self, o):
        return self._o(o) * self.inverse()

    def __pow__(self, k):
        k = int(k)
        base = self if k >= 0 else self.inverse()
        return NFElement(self.field, self.field._F.power(base.coords, abs(k)))

    def is_zero(self):
        return not any(self.coords)

    def __eq__(self, o):
        try:
            return self.coords == self._o(o).coords
        except (UnsupportedDomainError, TypeError):
            return False

    def __hash__(self):
        return hash(self.coords)

    def to_expr(self):
        return self.field.to_expr(self.coords)

    def embedding(self):
        """The exact algebraic number (qqbar) this element is mapped to."""
        return self.field._eval_alg(self.coords)

    def minimal_polynomial(self, x=None):
        from .algebraic import from_algnum
        a = self.embedding()
        x = _as_expr(x) if x is not None else api.symbol("x")
        e = api.number(0)
        for k, c in enumerate(_int_list(a)):
            e = e + c * x**k
        return e

    def __repr__(self):
        return str(self.to_expr())


def number_field(alpha) -> NumberField:
    """The number field Q(alpha) for an algebraic number (or list of them)."""
    return NumberField(alpha)


# ------------------------------------------------------------------------------------------------ Trager

def _split_irreducible(field, ops, P, nv, main=0):
    """Irreducible factors over K of the square-free polynomial P (dict over K, variables 0..nv-1), as dicts."""
    F = field._F
    if not P:
        return []
    names = [f"v{i}" for i in range(nv)]
    if F.d == 1:
        # K = Q: the polynomial is rational
        qd = {e: c[0] for e, c in P.items()}
        e = api.parse(_qpoly_str(qd, names))
        _, parts = _factor_q_parts(e)
        out = []
        for base, k in parts:
            bd = _qdict_from_expr(base, names)
            out.append(_embed_q(ops, bd))
        return out
    tname = _unique_name("tt", names)
    hexpr = api.parse(" + ".join(f"({c.numerator}/{c.denominator})*{tname}^{k}" for k, c in enumerate(F.h) if c))
    tsym = api.symbol(tname)
    degs = [ops.degree(P, v) for v in range(nv)]
    v0 = main
    for s in itertools.chain([0], *[(k, -k) for k in range(1, 60)]):
        delta = F.scale(F.gen, -s)                      # x -> x - s t
        Ps = ops.shift(P, v0, delta)
        fs = api.parse(_qpoly_str(Ps, names, tname))
        N = _core.resultant(hexpr, fs, tsym)
        N = api.expand(N)
        const, parts = _factor_q_parts(N)
        if any(k > 1 for _, k in parts):
            continue
        out = []
        for base, _ in parts:
            bd = _embed_q(ops, _qdict_from_expr(base, names))
            g = ops.gcd(Ps, bd)
            if not g or all(sum(e) == 0 for e in g):
                continue
            g = ops.shift(g, v0, F.scale(F.gen, s))
            out.append(g)
        return out
    raise UnsupportedDomainError("factor over a number field: no suitable shift found")


def _user_coords(field, c):
    """Coordinates of the element c (theta basis) in the product basis of the user's generators."""
    if field._basis is None:
        field._build_basis()
    if field.pe is None:
        return [c[0]]
    exps, inv, irr = field._basis
    coef = [Fr(0)] * len(exps)
    for j, cj in enumerate(c):
        if cj:
            for i, v in enumerate(inv[j]):
                if v:
                    coef[i] += cj * v
    return coef


def _normalise(field, ops, g):
    """Scale g: monic when the lead coefficient is irrational, else integral and primitive in the user's basis."""
    F = ops.F
    e, lc = ops.lead(g)
    if any(lc[1:]) and field.pe is not None and any(_user_coords(field, lc)[1:]):
        return ops.monic(g)
    allc = [x for c in g.values() for x in _user_coords(field, c)]
    den = 1
    for x in allc:
        den = den * x.denominator // _igcd(den, x.denominator)
    num = 0
    for x in allc:
        num = _igcd(num, int(x * den))
    g = ops.scale(g, F.conv(Fr(den, num) if num else Fr(1)))
    e, lc = ops.lead(g)
    first = next((a for a in _user_coords(field, lc) if a), Fr(1))
    if first < 0:
        g = ops.scale(g, F.conv(-1))
    return g


def _factor_dict(field, ops, P, nv):
    """(constant element, [(irreducible factor, multiplicity)]) of P over K."""
    F = field._F
    if not P:
        return F.zero, []
    # variables that occur
    occ = [v for v in range(nv) if ops.degree(P, v) > 0]
    if not occ:
        return next(iter(P.values())), []
    main = occ[0]
    # square-free part
    g = {}
    for v in occ:
        g = ops.gcd(g, ops.deriv(P, v)) if g else ops.deriv(P, v)
    g = ops.gcd(P, g)
    S = ops.divexact(P, g) if g and any(sum(e) for e in g) else P
    facs = _split_irreducible(field, ops, S, nv, main)
    facs = [_normalise(field, ops, f) for f in facs]
    out = []
    rest = P
    for f in facs:
        k = 0
        while True:
            q = ops.divexact(rest, f)
            if q is None:
                break
            rest, k = q, k + 1
        if k == 0:
            raise UnsupportedDomainError("factor over a number field: internal inconsistency")
        out.append((f, k))
    if len(rest) > 1 or (rest and next(iter(rest)) != ops.z):
        raise UnsupportedDomainError("factor over a number field: internal inconsistency")
    const = rest[ops.z] if rest else F.zero
    return const, out


def _poly_from_expr(e, names, field_gens):
    """Terms of e as {exponent tuple: Expr coefficient}."""
    e = api.expand(_as_expr(e))
    terms = e.args if e.kind == "add" else [e]
    idx = {n: i for i, n in enumerate(names)}
    out: dict = {}
    for t in terms:
        ex = [0] * len(names)
        coef = []
        for f in (t.args if t.kind == "mul" else [t]):
            if f.is_symbol() and f.name in idx:
                ex[idx[f.name]] += 1
            elif f.kind == "pow" and f.args[0].is_symbol() and f.args[0].name in idx:
                k = f.args[1]
                if k.kind != "number" or _fr(k).denominator != 1 or _fr(k) < 0:
                    raise UnsupportedDomainError(f"not a polynomial: {t}")
                ex[idx[f.args[0].name]] += int(_fr(k))
            elif _core.free_symbols(f):
                raise UnsupportedDomainError(f"not a polynomial: {t}")
            else:
                coef.append(f)
        c = api.number(1)
        for f in coef:
            c = c * f
        key = tuple(ex)
        out[key] = out[key] + c if key in out else c
    return out


def _split_extension(ext):
    """(list of generators, automatic flag) from the user's ``extension`` value."""
    if ext is None:
        return [], False
    if isinstance(ext, NumberField):
        return list(ext.generators), False
    if isinstance(ext, str):
        if ext.lower() == "automatic":
            return [], True
        ext = api.parse(ext)
    if isinstance(ext, (list, tuple)):
        gens, auto = [], False
        for x in ext:
            g, a = _split_extension(x)
            gens += g
            auto = auto or a
        return gens, auto
    ext = _as_expr(ext)
    if ext.kind == "symbol" and ext.name.lower() == "automatic":
        return [], True
    if ext.kind == "call" and ext.name == "list":
        return _split_extension(list(ext.args))
    return [ext], False


def factor_over(p, extension=None, variables=None, field: NumberField | None = None):
    """Factor the polynomial ``p`` over Q(extension): an algebraic number such as ``sqrt(2)`` or ``I``, a list of them, a
    :class:`NumberField`, or ``"automatic"`` (the algebraic numbers in the coefficients). Univariate and multivariate.

    >>> from wolfsymb import parse
    >>> factor_over(parse("x^4 + 1"), parse("I"))
    (x^2 - I) * (x^2 + I)
    """
    p = _as_expr(p)
    gens, auto = _split_extension(extension)
    names = sorted(s.name if hasattr(s, "name") else str(s) for s in _core.free_symbols(p))
    if variables is not None:
        names = [str(v) for v in variables]
    if not names:
        return p
    nv = len(names)
    # algebraic numbers in the coefficients
    pd = _poly_from_expr(p, names, gens)
    coef_alg = {}
    for key, c in pd.items():
        if c.kind == "number" and api.im(c) == 0:
            continue
        coef_alg[key] = c
    extra = []
    for c in coef_alg.values():
        a = _alg(c)
        if not a.is_rational():
            if c.kind == "mul":        # a rational multiple does not enlarge the field: keep the irrational part
                rest = [t for t in c.args if t.kind != "number" or api.im(t) != 0]
                c = rest[0] if len(rest) == 1 else c
            extra.append(c)
    all_gens = gens + extra
    if field is None or extra:
        field = NumberField(all_gens) if all_gens else NumberField([])
    F = field._F
    ops = _Ops(F, nv)
    P = {}
    for key, c in pd.items():
        a = _alg(c)
        P[key] = field._coordinates(a)
    P = {k: v for k, v in P.items() if not F.is_zero(v)}
    const, facs = _factor_dict(field, ops, P, nv)
    syms = [api.symbol(n) for n in names]

    def to_e(poly):
        out = api.number(0)
        for e, c in poly.items():
            term = field.to_expr(c)
            for s, k in zip(syms, e):
                if k:
                    term = term * s**k
            out = out + term
        return out

    res = field.to_expr(const)
    for f, k in facs:
        res = res * (to_e(f) ** k if k > 1 else to_e(f))
    return res


# ------------------------------------------------------------------------------------------------ splitting field

def splitting_field(p, x=None, max_degree: int = _MAX_SPLIT_DEGREE) -> NumberField:
    """The splitting field of the polynomial ``p`` over Q (degree at most ``max_degree``, default 24) as a
    :class:`NumberField` with a primitive element; its attribute ``roots`` lists the roots as field elements."""
    p = _as_expr(p)
    syms = sorted(_core.free_symbols(p), key=lambda s: s.name)
    if x is None:
        if len(syms) != 1:
            raise UsageError("splitting_field: give the variable")
        x = syms[0]
    x = _as_expr(x)
    qd = _qdict_from_expr(p, [x.name])
    cs = [qd.get((k,), Fr(0)) for k in range(max(e[0] for e in qd) + 1)]
    den = _lc_den(cs)
    icoef = [str(int(c * den)) for c in cs]
    const, parts = _factor_q_parts(p)
    alg_roots = []
    for base, _ in parts:
        bd = _qdict_from_expr(base, [x.name])
        bc = [bd.get((k,), Fr(0)) for k in range(max(e[0] for e in bd) + 1)]
        dn = _lc_den(bc)
        alg_roots += list(AlgNum.all_roots([str(int(c * dn)) for c in bc]))
    gens: list = []
    field = NumberField([])
    for _ in range(64):
        F = field._F
        ops = _Ops(F, 1)
        if field.pe is None:
            Pd = {(k,): F.conv(c) for k, c in enumerate(cs) if c}
        else:
            Pd = {(k,): F.conv(c) for k, c in enumerate(cs) if c}
        const_el, facs = _factor_dict(field, ops, Pd, 1)
        bad = [f for f, k in facs if ops.degree(f, 0) > 1]
        if not bad:
            break
        g = min(bad, key=lambda f: ops.degree(f, 0))
        if field.degree * ops.degree(g, 0) > max_degree:
            raise UnsupportedDomainError(f"splitting_field: the degree of the field exceeds {max_degree}")
        root = None
        for r in alg_roots:
            val = AlgNum.integer(0)
            for k in range(ops.degree(g, 0), -1, -1):
                c = field._eval_alg(g.get((k,), F.zero))
                val = val.mul(r).add(c)
            if val.is_zero():
                root = r
                break
        if root is None:
            raise UnsupportedDomainError("splitting_field: could not identify a root")
        gens.append(root)
        field = NumberField(gens)
        if field.degree > max_degree:
            raise UnsupportedDomainError(f"splitting_field: the degree of the field exceeds {max_degree}")
    field.roots = [field.element(r) for r in alg_roots]
    return field


# ------------------------------------------------------------------------------------------------ script

def _ext_arg(v):
    return v


def _s_number_field(*args):
    gens = []
    for a in args:
        gens += list(a) if isinstance(a, (list, tuple)) else [a]
    return NumberField(gens)


def _s_primitive_element(*args):
    gens = []
    for a in args:
        gens += list(a) if isinstance(a, (list, tuple)) else [a]
    pe = primitive_element(gens)
    return [pe.theta, pe.minimal_polynomial, pe.expressions]


def _s_splitting_field(p, x=None, *opts):
    f = splitting_field(p, x)
    return [f.theta, f.minimal_polynomial()]


SCRIPT_FUNCTIONS = {
    "numberField": _s_number_field,
    "primitiveElement": _s_primitive_element,
    "splittingField": _s_splitting_field,
}
