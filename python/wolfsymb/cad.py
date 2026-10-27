"""Cylindrical algebraic decomposition and real quantifier elimination (core plan C5b).

>>> from wolfsymb import parse, symbol
>>> from wolfsymb.cad import cylindrical_decomposition, reduce_real, find_instance_real, resolve_real
>>> x, y = symbol("x"), symbol("y")
>>> cylindrical_decomposition(parse("x^2 + y^2 < 1"), [x, y])
(-1 < x) && (x < 1) && (-sqrt(1 - x^2) < y) && (y < sqrt(1 - x^2))
>>> reduce_real(parse("x^2 + y^2 < 1 && x + y > 1"), [x, y])
>>> find_instance_real(parse("x^2 + y^2 == 1 && x*y > 1/4"), [x, y])
>>> a, b, c = symbol("a"), symbol("b"), symbol("c")
>>> resolve_real(parse("a*x^2 + b*x + c > 0"), forall=[x], free=[a, b, c])

**What it computes.** Formulas are Boolean combinations (``and``, ``or``, ``not``) of polynomial relations
(``eq ne lt le``; ``gt``/``ge`` are stored by the kernel as ``lt``/``le`` with swapped sides) with rational
coefficients, over the real variables ``vars = [x1, ..., xn]``. The first variable is the *outermost* one of the
cylinder (cells are described as x1 in an interval, then x2 between roots depending on x1, ...); the last variable is
projected first. This is Mathematica's convention for ``CylindricalDecomposition[f, {x1, ..., xn}]``.

**Algorithm.**

* *Projection* (C++, ``cpp/cad/project.cpp`` on FLINT ``fmpz_mpoly``; McCallum, "An improved projection operation
  for cylindrical algebraic decomposition of three-dimensional space", J. Symbolic Comput. 5, 1988, and "An improved
  projection operation for CAD", 1998: leading coefficients, discriminants, resultants, order-invariance instead of
  Collins' subresultant coefficients), with the treatment of vanishing leading coefficients of C. W. Brown,
  "Improved projection for cylindrical algebraic decomposition", J. Symbolic Comput. 32 (2001): a polynomial
  contributes the irreducible factors of its coefficients from the leading one down to the first constant. Every set
  is a set of irreducible, primitive, pairwise distinct factors of Z[x1..xk], so the projection never contains a
  repeated factor. McCallum's projection needs well-orientedness: when a projection factor vanishes identically over
  a cell of positive dimension the lifting reports it and the computation is repeated with the projection of Collins
  improved by H. Hong ("An improvement of the projection operator in cylindrical algebraic decomposition", ISSAC
  1990: leading coefficients and principal subresultant coefficients of all reducta), which is always complete.
* *Equational constraints* (S. McCallum, "On projection in CAD-based quantifier elimination with equational
  constraints", ISSAC 1999): when the formula is a conjunction containing an equation f = 0 with f irreducible
  and involving the last variable, the first projection keeps only the coefficients and the discriminant of f
  and the resultants res(f, g) with the other polynomials g (no res(g, h)), and only f is lifted at the last level:
  every cell there is truth-invariant (false off f = 0, constant on its sections), for decompositions and for
  quantifier elimination alike. If f vanishes identically over a cell of positive dimension the reduced projection
  is not used.
* *Lifting with validated numerics* (C++, ``cpp/cad/lift.cpp``; A. Strzebonski, "Cylindrical algebraic
  decomposition using validated numerics", J. Symbolic Comput. 41, 2006, Mathematica's own method). A sample
  coordinate is a rational, an exact FLINT ``qqbar`` number, or an Arb ball that provably isolates a real root of a
  stack polynomial and is refined on demand by recomputing the stack at a higher precision. Over a rational point a
  stack is exact (integer factorisation, certified isolation); over an algebraic point the stack polynomials have
  ball coefficients and their real roots are isolated by ``acb_poly_find_roots`` (Newton inclusion discs) with a
  conjugate test for reality. What numerics cannot prove comes from the projection: a projection factor vanishes at
  a sample exactly when the sample records it (a section records every polynomial vanishing there), so the
  discriminant says whether p has a multiple root and the resultant whether p and q share one; a unique double or
  common root (first principal subresultant coefficient proved nonzero) is located from S_1. Other degenerate stacks
  are computed exactly over Q(alpha) (FLINT ``nf``) or Q(alpha)[beta]/(phi): Euclid, Yun's squarefree decomposition
  and a coprime basis, with dynamic evaluation (Della Dora, Dicrescenzo and Duval, EUROCAL 1985) when phi factors;
  samples with three or more irrational coordinates use the norm Res_t(h(t), g(t, u)) (Trager, ISSAC 1976) in
  Python with qqbar verification. Signs of polynomials at samples are decided the same way (ball arithmetic, zero
  only when recorded or proved by an exact gcd). Sector samples are the simplest rationals between the isolating
  balls, so full-dimensional cells (and find-instance witnesses) need no algebraic arithmetic (A. Strzebonski,
  "Solving systems of strict polynomial inequalities", J. Symbolic Comput. 29, 2000). Validated coordinates are
  made exact (iterated resultants with ``fmpz_mpoly``) only for output: values of sections over points and witnesses.
* *Quantifier elimination.* Collins and Hong, "Partial cylindrical algebraic decomposition for quantifier
  elimination", J. Symbolic Comput. 12 (1991): the free variables come first, the quantified ones are lifted
  lazily and the search stops at the first witness of an exists (the first counterexample of a forall), so
  the stacks above most cells are never built completely. ``find_instance_real`` is the same lazy search.
* *Simplification of the output.* Adjacent cells of a stack whose descriptions are equal (the same bounding
  roots, compared by polynomial and root number, also across a section that degenerates, such as the
  ends -1 and 1 of the disc) are merged into one interval, giving ``-1 <= x <= 1`` and ``x < -1 || x > 1``.
  Cells are *not* merged when their bounding functions differ. The result is nested as Mathematica's
  (``0 < x < 1 && (y == f || y == g)``); a section over a point is written as its exact value (``x == 1 && y == 0``),
  rational section values are substituted into the inner bounds; quantifier elimination answers are in Reduce style
  (``abs(a) <= c`` for symmetric bounds, ``a != c`` for two open pieces around a point).
* Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski, cvc5 or libpoly code was consulted. G. E. Collins, "Quantifier
  elimination for real closed fields by cylindrical algebraic decomposition", Automata Theory and Formal
  Languages, LNCS 33, 1975, is the original algorithm.

Complexity: doubly exponential in the number of variables in the worst case (Davenport and Heintz); in
practice the cost is the number and degree of the projection polynomials and of the algebraic sample points.

**Interface for Stage 9** (``reduce``/``findInstance`` of the physics roadmap). The univariate subset of
PW-09.1/09.2 stays with ``polytools.root_intervals`` sign charts; for several variables, parameters, or
quantifiers dispatch to

* ``reduce_real(formula, vars, *, exists=(), forall=(), free=None)`` : an Expr (``true``, ``false`` or a Boolean
  combination of relations) equivalent over the reals;
* ``find_instance_real(formula, vars, n=1)`` : a list of at most ``n`` dicts ``{var: exact value}``
  (rationals, or ``root`` objects when no rational witness exists); an empty list proves there is none;
* ``decompose(formula, vars)`` : the list of :class:`Cell` objects (the CAD itself, with ``Cell.truth``).

A :class:`Cell` has ``index`` (Collins index, one positive integer per variable, odd = sector, even = section),
``dimension``, ``sample`` (a tuple of exact numbers, Expr: rationals or ``root`` objects), ``levels`` (a tuple of
:class:`Level`: ``kind`` "sector" or "section", ``lower`` and ``upper`` :class:`Bound` objects or None for -oo
and +oo; for a section both are the same bound) and ``truth``. A :class:`Bound` is the ``index``-th real root (with
multiplicity, counted from 1) of ``poly(x1, ..., xk)`` as a polynomial in ``x_k``; ``Bound.expr`` is the explicit
expression (radicals for degree 1 and 2) or ``indexedRoot(poly, xk, index)``. Cells are listed in
lexicographic order of their index. ``Cell.condition(vars)`` gives the Expr description.

Names in scripts: ``cylindricalDecomposition``, ``solveAlways``, ``resolve`` (see ``script_builtins``).
"""

from __future__ import annotations

import threading
from dataclasses import dataclass
from fractions import Fraction
from functools import cmp_to_key
from math import ceil, floor, gcd, isqrt, lcm

from . import _core, api
from .api import Expr, expand, free_symbols, number
from .errors import UnsupportedDomainError, UsageError

AlgNum = _core.AlgNum

__all__ = ["Cell", "Level", "Bound", "decompose", "cylindrical_decomposition", "reduce_real", "find_instance_real",
           "solve_always", "resolve_real", "script_builtins"]

SECTOR, SECTION = 1, 2


# ------------------------------------------------------------------------------------------------ exact numbers

def _a(v):
    if isinstance(v, AlgNum):
        return v
    v = Fraction(v)
    return AlgNum.rational(str(v.numerator), str(v.denominator))


def _norm(a):
    if a.is_rational():
        n, d = a.rational_value()
        return Fraction(int(n), int(d))
    return a


def _cmp(u, v):
    if isinstance(u, Fraction) and isinstance(v, Fraction):
        return (u > v) - (u < v)
    return _a(u).compare_real(_a(v))


_KEY = cmp_to_key(_cmp)


def _sgn(v):
    return ((v > 0) - (v < 0)) if isinstance(v, Fraction) else v.sign()


def _is_zero(v):
    return v == 0 if isinstance(v, Fraction) else v.is_zero()


def _expr_of(v):
    """An exact real number as an Expr: rationals, radicals for degree 2 and for binomials (-7^(1/3)), else root."""
    if isinstance(v, Fraction):
        return number(v)
    from .algebraic import from_algnum
    if v.degree() > 2:
        mp = v.minimal_polynomial()
        nz = [i for i, c in enumerate(mp) if c != "0"]
        if len(nz) == 2 and nz[0] == 0:
            q = Fraction(-int(mp[0]), int(mp[nz[1]]))
            mag = number(abs(q)) ** number(Fraction(1, nz[1]))
            return mag if v.sign() > 0 else -mag
    return from_algnum(v)


def _bracket(v, digits):
    """Rational endpoints enclosing the real number v (exact for a Fraction)."""
    if isinstance(v, Fraction):
        return v, v
    re, _im, _d, _d2, rad, _ok = v.enclosure(digits)
    mid = Fraction(re)
    pad = Fraction(float(rad)).limit_denominator(10 ** 40) * 2 + Fraction(1, 10 ** (digits - 3))
    return mid - pad, mid + pad


def _simplest(lo, hi):
    """The rational of smallest denominator in [lo, hi]."""
    if lo > 0 or hi < 0:
        if hi < 0:
            return -_simplest(-hi, -lo)
        fl = floor(lo)
        if Fraction(fl) == lo:
            return Fraction(lo)
        if fl + 1 <= hi:
            return Fraction(fl + 1)
        return fl + 1 / _simplest(1 / (hi - fl), 1 / (lo - fl))
    return Fraction(0)


def _between(lo, hi):
    """A rational strictly between the exact reals lo < hi (None is -oo / +oo)."""
    if lo is None and hi is None:
        return Fraction(0)
    digits = 30
    while True:
        if lo is None:
            return Fraction(floor(_bracket(hi, digits)[0]) - 1)
        if hi is None:
            return Fraction(ceil(_bracket(lo, digits)[1]) + 1)
        a = _bracket(lo, digits)[1]
        b = _bracket(hi, digits)[0]
        if a < b:
            q = _simplest(a, b)
            if _cmp(lo, q) < 0 < _cmp(hi, q) or (_cmp(lo, q) < 0 and _cmp(q, hi) < 0):
                return q
            q = (a + b) / 2
            if _cmp(lo, q) < 0 and _cmp(q, hi) < 0:
                return q
        digits *= 2
        if digits > 20000:
            raise UnsupportedDomainError("cad: cannot separate two algebraic numbers")


# ------------------------------------------------------------------------------------------------ polynomials

_T = api.symbol("cadT")
_U = api.symbol("cadU")


def _factor_list(e):
    """[(irreducible factor, exponent)] of a polynomial, constants dropped."""
    e = api.factor(e)
    out = []
    for t in (list(e.args) if e.kind == "mul" else [e]):
        if t.is_number():
            continue
        if t.kind == "pow" and t.args[1].is_number():
            out.append((t.args[0], int(t.args[1].to_python())))
        else:
            out.append((t, 1))
    return out


def _canon(f):
    """The sign-normalised expanded form and its key."""
    f = expand(f)
    g = expand(-f)
    a, b = str(f), str(g)
    return (f, a) if a <= b else (g, b)


def _fr(e):
    return Fraction(e.to_python())


class _Poly:
    """A projection polynomial with its coefficient lists prepared for evaluation; ``cz`` (factors of the
    coefficients of the chain), ``disc`` (factors of the discriminant) and ``lifted`` are the projection data the
    lifting engine uses."""

    __slots__ = ("_expr", "key", "level", "deg", "terms", "cof", "id", "cz", "disc", "lifted", "vars", "bounds")

    def __init__(self, expr, key, vars_, terms=None):
        self._expr, self.key, self.vars = expr, key, vars_
        self.bounds = {}
        if terms is None:
            d = api.coefficients(expr, list(vars_))
            terms = [(tuple(k), _fr(c)) for k, c in d.items()]
        self.terms = terms
        lev = 0
        for k, _c in self.terms:
            for i, e in enumerate(k):
                if e and i + 1 > lev:
                    lev = i + 1
        self.level = lev
        self.deg = max((k[lev - 1] for k, _c in self.terms), default=0) if lev else 0
        self.cof = {}
        if lev:
            for k, c in self.terms:
                self.cof.setdefault(k[lev - 1], []).append((k[:lev - 1], c))

    @property
    def expr(self):
        if self._expr is None:
            parts = []
            for ex, c in self.terms:
                mon = "*".join(f"{v}^{e}" for v, e in zip(self.vars, ex) if e)
                parts.append(f"({c})" + ("*" + mon if mon else ""))
            self._expr = expand(api.parse(" + ".join(parts) or "0"))
        return self._expr

    def __repr__(self):
        return f"_Poly({self.expr})"


def _eval_terms(terms, pre):
    """Value of sum c * prod pre_i^e_i at the point pre (Fractions / AlgNum)."""
    if not terms:
        return Fraction(0)
    alg = [i for i, v in enumerate(pre) if not isinstance(v, Fraction)]
    if not alg:
        acc = Fraction(0)
        for ex, c in terms:
            t = c
            for i, e in enumerate(ex):
                if e:
                    t *= pre[i] ** e
            acc += t
        return acc
    if len(alg) == 1:         # polynomial in one algebraic coordinate with rational coefficients
        a = alg[0]
        cs: dict = {}
        for ex, c in terms:
            t = c
            for i, e in enumerate(ex):
                if e and i != a:
                    t *= pre[i] ** e
            ea = ex[a] if a < len(ex) else 0
            cs[ea] = cs.get(ea, 0) + t
        top = max(cs)
        lst = [(str(Fraction(cs.get(i, 0)).numerator), str(Fraction(cs.get(i, 0)).denominator)) for i in range(top + 1)]
        return _norm(pre[a].evaluate_rational_poly(lst))
    acc = None
    for ex, c in terms:
        r = c
        t = None
        for i, e in enumerate(ex):
            if not e:
                continue
            if isinstance(pre[i], Fraction):
                r *= pre[i] ** e
            else:
                p = pre[i].pow_integer(e)
                t = p if t is None else t.mul(p)
        v = _a(r) if t is None else t.mul(_a(r))
        acc = v if acc is None else acc.add(v)
    return _norm(acc)


# ------------------------------------------------------------------------------------------------ real roots

def _real_roots_of_factor(base):
    """[(value)] real roots (Fraction or AlgNum) of an irreducible polynomial in _U."""
    co = api.coefficients(base, _U)
    dd = max(co)
    fr = [_fr(co[i]) if i in co else Fraction(0) for i in range(dd + 1)]
    if dd == 1:
        return [-fr[0] / fr[1]]
    L = lcm(*[c.denominator for c in fr])
    ints = [int(c * L) for c in fr]
    g = gcd(*ints)
    ints = [i // g for i in ints]
    if ints[-1] < 0:
        ints = [-i for i in ints]
    rr = [r for r in AlgNum.all_roots([str(i) for i in ints]) if r.is_real()]
    rr.sort(key=_KEY)
    return rr


def _roots_q(cs):
    """Real roots with multiplicities of the polynomial with Fraction coefficients cs (low to high)."""
    deg = len(cs) - 1
    if deg <= 0:
        return []
    if deg == 1:
        return [(-cs[0] / cs[1], 1)]
    g = number(0)
    for i, c in enumerate(cs):
        if c:
            g = g + number(c) * _U ** i
    out = []
    for base, ex in _factor_list(g):
        for r in _real_roots_of_factor(base):
            out.append((r, ex))
    return out


def _horner(algs, rho):
    acc = algs[-1]
    for c in reversed(algs[:-1]):
        acc = acc.mul(rho).add(c)
    return acc


def _roots_alg(cs):
    """Real roots with multiplicities of a polynomial whose coefficients (Fraction / AlgNum) are algebraic."""
    from .numberfield import primitive_element
    nonrat = [c for c in cs if not isinstance(c, Fraction)]
    pe = primitive_element(nonrat)
    h = pe.poly
    hT = number(0)
    for i, c in enumerate(h):
        if c:
            hT = hT + int(c) * _T ** i
    it = iter(pe.reps)
    G = number(0)
    for j, c in enumerate(cs):
        if isinstance(c, Fraction):
            rep = number(c)
        else:
            r = next(it)
            rep = number(0)
            for k, q in enumerate(r):
                if q:
                    rep = rep + number(Fraction(q)) * _T ** k
        if not (isinstance(rep, Expr) and rep.is_number() and rep.to_python() == 0):
            G = G + rep * _U ** j
    N = expand(api.resultant(hT, G, _T))
    algs = [_a(c) for c in cs]
    derivs = None
    # coefficient coordinates in 1, theta, ... (rationals are constant polynomials) for the conjugate test
    coords, it = [], iter(pe.reps)
    for c in cs:
        coords.append([c] if isinstance(c, Fraction) else [Fraction(q) for q in next(it)])
    conj = _conjugate_balls(coords, pe)
    out = []
    for base, _ex in _factor_list(N):
        for r in _real_roots_of_factor(base):
            ra = _a(r)
            verdict = _conjugate_test(conj, ra)
            if verdict is False:
                continue
            if verdict is None and not _horner(algs, ra).is_zero():
                continue
            m = 1 if verdict == "simple" else None
            if m is None:
                if derivs is None:
                    derivs, cur = [], algs
                    while len(cur) > 1:
                        cur = [cur[i].mul(AlgNum.integer(i)) for i in range(1, len(cur))]
                        derivs.append(cur)
                m = 1
                for d in derivs:
                    if _horner(d, ra).is_zero():
                        m += 1
                    else:
                        break
            out.append((_norm(ra), m))
    return out


def _ball(a, digits):
    """A complex interval containing the algebraic number a (midpoint strings widened by their rounding)."""
    from mpmath import iv
    re, im, _rd, _id, rad = a.enclosure(digits)[:5]
    w = iv.mpf(rad) + iv.mpf(10) ** (-digits + 2) * (1 + abs(iv.mpf(re)) + abs(iv.mpf(im)))
    return iv.mpc(iv.mpf(re) + iv.mpf([-w.b, w.b]), iv.mpf(im) + iv.mpf([-w.b, w.b]))


def _conjugate_balls(coords, pe, digits=40):
    """For each conjugate theta_sigma of theta: (is it theta, balls of the coefficients c_j(theta_sigma)), or None."""
    from mpmath import iv
    iv.dps = digits + 10
    try:
        thetas = AlgNum.all_roots([str(int(c)) for c in pe.poly])
    except Exception:  # noqa: BLE001
        return None
    out = []
    for t in thetas:
        tb = _ball(t, digits)
        cb = []
        for co in coords:
            v, tp = iv.mpc(0), iv.mpc(1)
            for q in co:
                if q:
                    v += iv.mpf(q.numerator) / q.denominator * tp
                tp *= tb
            cb.append(v)
        out.append((t.equals(pe.theta_alg), cb))
    return out


def _conjugate_test(conj, r, digits=40):
    """Decide g(r) = 0 for g(u) = sum_j c_j(theta) u^j without exact arithmetic. r is a root of the norm
    prod_sigma g_sigma, so some conjugate g_sigma vanishes at r: if the ball of g(r) excludes 0, False; if it is
    the only conjugate whose ball contains 0, g(r) = 0, and "simple" when the ball of g'(r) also excludes 0.
    None when the balls do not decide (common roots of conjugates): the caller checks exactly."""
    from mpmath import iv
    if conj is None:
        return None
    iv.dps = digits + 10
    rb = _ball(r, digits)
    zero = lambda z: 0 in z.real and 0 in z.imag

    def horner(cb):
        acc = cb[-1]
        for c in reversed(cb[:-1]):
            acc = acc * rb + c
        return acc

    own, others, own_cb = None, 0, None
    for is_theta, cb in conj:
        hit = zero(horner(cb))
        if is_theta:
            own, own_cb = hit, cb
        elif hit:
            others += 1
    if own is None:
        return None
    if not own:
        return False
    if others:
        return None
    d = [j * c for j, c in enumerate(own_cb)][1:]
    return "simple" if d and not zero(horner(d)) else True


def _uni_roots(cs):
    """Sorted real roots [(value, multiplicity)] of sum cs[i] t^i; None for the zero polynomial."""
    while cs and _is_zero(cs[-1]):
        cs = cs[:-1]
    if not cs:
        return None
    if all(isinstance(c, Fraction) for c in cs):
        r = _roots_q(cs)
    else:
        r = _roots_alg(cs)
    r.sort(key=lambda t: _KEY(t[0]))
    return r


# ------------------------------------------------------------------------------------------------ formulas

_NEG = {"<": ">=", "<=": ">", ">": "<=", ">=": "<", "==": "!=", "!=": "=="}
_TEST = {"<": lambda s: s < 0, "<=": lambda s: s <= 0, ">": lambda s: s > 0, ">=": lambda s: s >= 0,
         "==": lambda s: s == 0, "!=": lambda s: s != 0}


class _Formula:
    """A formula as a tree over atoms ``poly op 0``; ``polys`` are the expanded atom polynomials."""

    def __init__(self, f, vars_):
        self.vars = vars_
        self.polys: list = []
        self._index: dict = {}
        self.tree = self._build(f, False)

    def _atom(self, a, b, op):
        p = expand(a - b)
        if not p.is_number():
            extra = free_symbols(p) - set(self.vars)
            if extra:
                raise UnsupportedDomainError(
                    "cad: the formula has symbols outside the variable list: " + ", ".join(sorted(map(str, extra))))
        k = str(p)
        if k not in self._index:
            self._index[k] = len(self.polys)
            self.polys.append(p)
        return ("atom", self._index[k], op)

    def _build(self, f, neg):
        if isinstance(f, bool):
            return ("const", f != neg)
        if isinstance(f, (list, tuple)):
            f = api.and_(*f)
        if isinstance(f, str):
            f = api.parse(f)
        if f.kind != "call":
            raise UnsupportedDomainError(f"cad: {f} is not a formula")
        n = f.name
        args = list(f.args)
        if n == "true" or n == "false":
            return ("const", (n == "true") != neg)
        if n == "not":
            return self._build(args[0], not neg)
        if n in ("and", "or"):
            kind = n if not neg else ("or" if n == "and" else "and")
            return (kind, [self._build(a, neg) for a in args])
        ops = {"lt": "<", "le": "<=", "eq": "==", "ne": "!="}
        if n in ops:
            op = ops[n]
            return self._atom(args[0], args[1], _NEG[op] if neg else op)
        raise UnsupportedDomainError(f"cad: unsupported head {n} in a real formula (use and/or/not and relations)")

    def conjuncts(self):
        t = self.tree
        out = []

        def walk(t):
            if t[0] == "and":
                for s in t[1]:
                    walk(s)
            else:
                out.append(t)
        walk(t)
        return out


# ------------------------------------------------------------------------------------------------ nodes

class _Ref:
    """The root number ``j`` (with multiplicity, from 1) of the projection polynomial ``pd`` over the sample of the
    engine node ``pre``."""
    __slots__ = ("pd", "j", "pre", "eng")

    def __init__(self, pd, j, pre, eng):
        self.pd, self.j, self.pre, self.eng = pd, j, pre, eng

    def same(self, o):
        return self.pd.key == o.pd.key and self.j == o.j


class _Node:
    __slots__ = ("kind", "val", "refs", "lo", "hi", "lov", "hiv", "zk", "children", "truth", "region", "pre", "pos", "id")

    def __init__(self, kind, val):
        self.kind, self.val = kind, val
        self.refs = self.lo = self.hi = None
        self.lov = self.hiv = None
        self.zk = frozenset()
        self.children = None
        self.truth = None
        self.region = None


class _Piece:
    __slots__ = ("lo", "loc", "hi", "hic", "sub", "node")

    def __init__(self, lo, loc, hi, hic, sub, node=None):
        self.lo, self.loc, self.hi, self.hic, self.sub, self.node = lo, loc, hi, hic, sub, node


def _refs_meet(a, b):
    if a is None or b is None:
        return a is None and b is None
    return any(x.same(y) for x in a for y in b)


def _compat(ra, rb):
    if isinstance(ra, bool) or isinstance(rb, bool):
        return ra is True and rb is True
    if len(ra) != len(rb):
        return False
    for p, q in zip(ra, rb):
        if p.loc != q.loc or p.hic != q.hic or not _refs_meet(p.lo, q.lo) or not _refs_meet(p.hi, q.hi):
            return False
        if not _compat(p.sub, q.sub):
            return False
    return True


def _nonempty(r):
    return r if isinstance(r, bool) else bool(r)


def _merge_children(ch):
    """Pieces describing the true part of a stack, adjacent equal descriptions merged."""
    pieces = []
    i, m = 0, len(ch)
    while i < m:
        if not _nonempty(ch[i].region):
            i += 1
            continue
        j = i
        # compatibility is not transitive (a section where two bounds cross meets the sectors on both sides through
        # different polynomials), so a cell joins the run only when it is compatible with every cell already in it
        while j + 1 < m and _nonempty(ch[j + 1].region) and \
                all(_compat(ch[k].region, ch[j + 1].region) for k in range(i, j + 1)):
            j += 1
        if ch[i].kind == SECTION:
            lo, loc = ch[i].refs, True
        else:
            lo, loc = ch[i].lo, False
        if ch[j].kind == SECTION:
            hi, hic = ch[j].refs, True
        else:
            hi, hic = ch[j].hi, False
        src = next((c for c in ch[i:j + 1] if c.kind == SECTOR), ch[i])
        node = ch[i].id if i == j and ch[i].kind == SECTION else None
        pieces.append(_Piece(lo, loc, hi, hic, src.region, node))
        i = j + 1
    return pieces


# ------------------------------------------------------------------------------------------------ engine

_QCODE = {None: 0, "E": 1, "A": 2}
_OPCODE = {"<": 0, "<=": 1, ">": 2, ">=": 3, "==": 4, "!=": 5}


def _signed_factors(e):
    """(sign of the constant factor, [(irreducible factor, exponent)]) with e = constant * prod factor^exponent."""
    e = api.factor(e)
    sign, out = 1, []
    for t in (list(e.args) if e.kind == "mul" else [e]):
        if t.is_number():
            if Fraction(t.to_python()) < 0:
                sign = -sign
            continue
        if t.kind == "pow" and t.args[1].is_number():
            out.append((t.args[0], int(t.args[1].to_python())))
        else:
            out.append((t, 1))
    return sign, out


class _Engine:
    """Projection (Python, FLINT factorisation through the kernel) and lifting (C++ ``CadEngine``)."""

    def __init__(self, formula, vars_, quant=None, use_ec=True, complete=False):
        self.vars = list(vars_)
        self.n = len(self.vars)
        self.F = formula if isinstance(formula, _Formula) else _Formula(formula, self.vars)
        self.quant = quant or ["E"] * self.n          # quantifier of each variable beyond the free ones
        self.P: list = [[] for _ in range(self.n + 2)]
        self.pds: list = []
        self._bykey: dict = {}
        self.res: list = []
        self._exact: dict = {}
        self._info: dict = {}
        # an equational constraint makes every cell of the last level truth-invariant (false off the equation,
        # constant on its sections), which is all that both decomposition and quantifier elimination need
        self.use_ec = use_ec and not complete
        self.complete = complete
        if complete:
            self._project()
            self._make_core()
        else:
            self._project_core()

    # ---- projection
    def _level(self, f):
        lev = 0
        for i, v in enumerate(self.vars):
            if api.degree(f, v) > 0:
                lev = i + 1
        return lev

    def _add(self, f):
        """The projection polynomial for the irreducible f (added if new), or None for a constant."""
        if f.is_number():
            return None
        g, key = _canon(f)
        pd = self._bykey.get(key)
        if pd is not None:
            return pd
        lev = self._level(g)
        if lev == 0:
            return None
        pd = _Poly(g, key, self.vars)
        pd.id = len(self.pds)
        pd.cz = None
        pd.disc = None
        pd.lifted = True
        self.pds.append(pd)
        self._bykey[key] = pd
        self.P[lev].append(pd)
        return pd

    def _add_factors(self, e):
        """Ids of the irreducible factors of e (added to the projection)."""
        if e.is_number():
            return []
        out = []
        for base, _ex in _factor_list(e):
            pd = self._add(base)
            if pd is not None and pd.id not in out:
                out.append(pd.id)
        return out

    def _project(self):
        n = self.n
        self.atoms = []
        for p in self.F.polys:
            if p.is_number():
                self.atoms.append((_sgn(_fr(p)), []))
                continue
            sign, fl = _signed_factors(p)
            facs = []
            for base, ex in fl:
                pd = self._add(base)
                if pd is None:      # a constant factor (cannot happen after factor)
                    continue
                if str(expand(base)) != pd.key:
                    sign = sign * (-1) ** ex
                facs.append((pd.id, ex))
            self.atoms.append((sign, facs))
        ec = self._pick_ec() if self.use_ec else None
        self.ec = ec
        if self.complete:
            self._project_hong()
            return
        for k in range(n, 1, -1):
            xk = self.vars[k - 1]
            polys = list(self.P[k])
            ecs = [f for f in polys if ec is not None and k == n and f.key == ec]
            for f in polys:
                if ecs and f is not ecs[0]:
                    f.lifted = False
                    continue
                cs = api.coefficients(f.expr, xk)
                cz = [None] * (f.deg + 1)
                for j in sorted(cs, reverse=True):
                    c = cs[j]
                    if c.is_number():
                        cz[j] = []
                        break
                    cz[j] = self._add_factors(c)
                f.cz = cz
                f.disc = self._add_factors(api.discriminant(f.expr, xk)) if f.deg >= 2 else []
            if ecs:
                e0 = ecs[0]
                for g in polys:
                    if g is not e0:
                        self.res.append((e0.id, g.id, self._add_factors(api.resultant(e0.expr, g.expr, xk))))
            else:
                for i in range(len(polys)):
                    for j in range(i + 1, len(polys)):
                        self.res.append((polys[i].id, polys[j].id,
                                         self._add_factors(api.resultant(polys[i].expr, polys[j].expr, xk))))
        for pd in self.P[1]:
            pd.cz = [[] if j == pd.deg else None for j in range(pd.deg + 1)]
            pd.disc = []

    def _project_hong(self):
        """Collins' projection with Hong's improvement (H. Hong, "An improvement of the projection operator in
        cylindrical algebraic decomposition", ISSAC 1990): the leading coefficients and the principal subresultant
        coefficients of all reducta. It needs no well-orientedness (nullified polynomials are allowed), so it is
        the fallback when a McCallum projection factor vanishes identically over a cell of positive dimension."""
        from .polytools import subresultants
        for k in range(self.n, 1, -1):
            xk = self.vars[k - 1]
            polys = list(self.P[k])
            red = {}
            for f in polys:
                cs = api.coefficients(f.expr, xk)
                f.cz = [self._add_factors(cs[j]) if j in cs else [] for j in range(f.deg + 1)]
                f.disc = self._add_factors(api.discriminant(f.expr, xk)) if f.deg >= 2 else []
                B, rs = f.expr, []
                while True:
                    d = api.degree(B, xk)
                    if d < 1:
                        break
                    rs.append(B)
                    if d >= 2:
                        for c in subresultants(B, api.diff(B, xk), xk):
                            self._add_factors(c)
                    B = expand(B - api.coefficients(B, xk)[d] * xk ** d)
                red[f.id] = rs
            for i in range(len(polys)):
                for j in range(len(polys)):
                    if i == j:
                        continue
                    f, g = polys[i], polys[j]
                    for B in red[f.id]:
                        for c in subresultants(B, g.expr, xk):
                            self._add_factors(c)
                    if i < j:
                        self.res.append((f.id, g.id, self._add_factors(api.resultant(f.expr, g.expr, xk))))
        for pd in self.P[1]:
            pd.cz = [[] if j == pd.deg else None for j in range(pd.deg + 1)]
            pd.disc = []

    def _pick_ec(self):
        """Key of an equation conjunct f = 0 with f irreducible involving the last variable."""
        best = None
        for t in self.F.conjuncts():
            if t[0] == "atom" and t[2] == "==":
                p = self.F.polys[t[1]]
                if p.is_number():
                    continue
                fl = _factor_list(p)
                if len(fl) == 1 and self._level(fl[0][0]) == self.n and self.n > 1:
                    key = _canon(fl[0][0])[1]
                    if best is None or len(key) < len(best):
                        best = key
        return best

    # ---- projection and lifting in C++ (the McCallum projection; the Collins-Hong one is computed above)
    def _project_core(self):
        F = self.F
        vs = list(self.vars)
        atoms = []
        for p in F.polys:
            if p.is_number():
                q = _fr(p)
                atoms.append([((0,) * self.n, f"{q.numerator}/{q.denominator}")])
                continue
            d = api.coefficients(p, vs)
            terms = []
            for k, c in d.items():
                q = _fr(c)
                terms.append((tuple(k), f"{q.numerator}/{q.denominator}"))
            atoms.append(terms)
        ec_cand = [t[1] for t in F.conjuncts() if t[0] == "atom" and t[2] == "=="] if self.use_ec else []
        tree, specs, amap = [], [], {}

        def flat(t):
            h = t[0]
            if h == "atom":
                key = (t[1], t[2])
                if key not in amap:
                    amap[key] = len(specs)
                    specs.append((t[1], _OPCODE[t[2]]))
                tree.append((2, [amap[key]]))
            elif h == "const":
                tree.append((3, [1 if t[1] else 0]))
            else:
                ch = [flat(u) for u in t[1]]
                tree.append((0 if h == "and" else 1, ch))
            return len(tree) - 1
        flat(F.tree)
        quant = [_QCODE[q] for q in self.quant]
        self.core, info, ec = _core.CadEngine.create(self.n, atoms, ec_cand, bool(self.use_ec), specs, tree, quant)
        for i, (level, deg, terms, lifted) in enumerate(info):
            pd = _Poly(None, i, vs, [(tuple(ex), Fraction(c)) for ex, c in terms])
            pd.id = i
            pd.lifted = lifted
            self.pds.append(pd)
            self.P[level].append(pd)
        self.ec = ec if ec >= 0 else None
        _LAST.ec = self.ec
        self.core.set_callbacks(self._exact_stack, self._exact_sign)

    # ---- the C++ lifting engine on the Python projection
    def _make_core(self):
        polys = []
        for pd in self.pds:
            k = pd.level
            den = 1
            for _ex, c in pd.terms:
                den = lcm(den, c.denominator)
            coef = []
            for j in range(pd.deg + 1):
                coef.append([(tuple(ex), str(int(c * den))) for ex, c in pd.cof.get(j, ())])
            polys.append((k, coef, pd.cz or [], pd.disc, bool(pd.lifted)))
        tree: list = []
        atoms: list = []
        amap: dict = {}

        def flat(t):
            h = t[0]
            if h == "atom":
                key = (t[1], t[2])
                if key not in amap:
                    s, facs = self.atoms[t[1]]
                    amap[key] = len(atoms)
                    atoms.append((s, facs, _OPCODE[t[2]]))
                tree.append((2, [amap[key]]))
            elif h == "const":
                tree.append((3, [1 if t[1] else 0]))
            else:
                ch = [flat(s) for s in t[1]]
                tree.append((0 if h == "and" else 1, ch))
            return len(tree) - 1
        flat(self.F.tree)
        quant = [_QCODE[q] for q in self.quant]
        self.core = _core.CadEngine(self.n, polys, self.res, atoms, tree, quant)
        self.core.set_complete(self.complete)
        self.core.set_callbacks(self._exact_stack, self._exact_sign)

    def level1_value(self, pid, j):
        """The exact value of root j of the level-1 polynomial pid (a section of the first stack)."""
        if not hasattr(self, "_level1"):
            self._level1 = {}
            _p, _l, _s, _r, _t, c0, nc = self.info(0)
            for i in range(1, max(nc, 0), 2):
                for ref in self.info(c0 + i)[3]:
                    self._level1[tuple(ref)] = c0 + i
        node = self._level1.get((pid, j))
        return None if node is None else self.exact_point(node)[0]

    # ---- exact fallbacks (called from C++)
    def info(self, node):
        r = self._info.get(node)
        if r is None:
            r = self._info[node] = self.core.node_info(node)
        return r

    def exact_point(self, node):
        """The sample of a node as exact values (Fraction or AlgNum)."""
        r = self._exact.get(node)
        if r is not None:
            return r
        if node == 0:
            return ()
        parent, _level, _section, refs = self.info(node)[:4]
        pre = self.exact_point(parent)
        c = self.core.coord(node)
        if c[0] == 2 and self.core.make_exact(node):
            c = self.core.coord(node)
        if c[0] == 0:
            v = Fraction(int(c[1]), int(c[2]))
        elif c[0] == 1:
            v = _norm(c[1])
        else:
            pid, j = refs[0]
            pd = self.pds[pid]
            roots = _uni_roots([_eval_terms(pd.cof.get(i, ()), pre) for i in range(pd.deg + 1)])
            v = None
            cnt = 0
            for val, m in roots or ():
                if cnt < j <= cnt + m:
                    v = val
                    break
                cnt += m
            if v is None:
                raise UnsupportedDomainError("cad: internal error (lost root)")
        r = self._exact[node] = pre + (v,)
        return r

    def _exact_stack(self, node, pids):
        pre = self.exact_point(node)
        out = []
        for pid in pids:
            pd = self.pds[pid]
            roots = _uni_roots([_eval_terms(pd.cof.get(i, ()), pre) for i in range(pd.deg + 1)])
            out.append(None if roots is None else [(_a(v), m) for v, m in roots])
        return out

    def _exact_sign(self, node, pid):
        pre = self.exact_point(node)
        return _sgn(_eval_terms(self.pds[pid].terms, pre))

    # ---- driving the lifting
    def nodes_tree(self, m, prune=True):
        """Python nodes of the first m levels (after ``core.build(m)``); a subtree without a true leaf is one node
        whose region is False."""
        rows = {r[0]: r for r in self.core.tree(m, prune)}
        pds = self.pds

        def mk(i):
            _i, parent, level, section, refs, truth, c0, nc, anyt = rows[i]
            nd = _Node(SECTION if section else SECTOR, None)
            nd.id = i
            if section:
                nd.refs = [_Ref(pds[p], j, parent, self) for p, j in refs]
            if not anyt:
                nd.truth = False
                nd.region = False
            elif level < m and nc >= 0:
                nd.children = [mk(c0 + t) for t in range(nc)]
                _link(nd.children)
            else:
                nd.truth = truth == 1
            return nd
        _i, _p, _l, _s, _r, _t, c0, nc, anyt = rows[0]
        if not anyt:
            return []
        top = [mk(c0 + t) for t in range(nc)]
        _link(top)
        return top


def _link(nodes):
    for i in range(0, len(nodes), 2):
        if i > 0:
            nodes[i].lo = nodes[i - 1].refs
        if i + 1 < len(nodes):
            nodes[i].hi = nodes[i + 1].refs


def _regions(nodes):
    for nd in nodes:
        if nd.region is False:
            continue
        if nd.children is None:
            nd.region = nd.truth
        else:
            _regions(nd.children)
            nd.region = _merge_children(nd.children)


# ------------------------------------------------------------------------------------------------ cells (public)

@dataclass(frozen=True)
class Bound:
    """The ``index``-th real root (with multiplicity, from 1) of ``poly`` as a polynomial in ``var``."""
    poly: Expr
    var: Expr
    index: int
    _ref: object = None

    @property
    def expr(self) -> Expr:
        return _bound_expr(self._ref) if self._ref is not None else \
            _INDEXED(self.poly, self.var, number(self.index))

    def __repr__(self):
        return f"Bound({self.expr})"


@dataclass(frozen=True)
class Level:
    kind: str                      # "sector" or "section"
    lower: Bound | None            # None: -oo
    upper: Bound | None            # None: +oo; for a section lower is upper

    def condition(self, v):
        if self.kind == "section":
            return api.eq(v, self.lower.expr)
        parts = []
        if self.lower is not None:
            parts.append(api.lt(self.lower.expr, v))
        if self.upper is not None:
            parts.append(api.lt(v, self.upper.expr))
        return api.and_(*parts) if parts else _TRUE()


@dataclass(frozen=True)
class Cell:
    index: tuple
    dimension: int
    sample: tuple
    levels: tuple
    truth: bool | None

    def condition(self, vars_) -> Expr:
        return api.and_(*[lv.condition(v) for lv, v in zip(self.levels, vars_)])


_ctx = api.symbol("x").context
_INDEXED = _core.function("indexedRoot", 3, _ctx)


def _TRUE():
    return api.parse("true")


def _FALSE():
    return api.parse("false")


# ------------------------------------------------------------------------------------------------ bound expressions

def _int_square_part(n):
    """n = s^2 r for a positive integer n (square factors of primes below 1000, or n a perfect square)."""
    r = isqrt(n)
    if r * r == n:
        return r, 1
    s, p = 1, 2
    while p * p <= n and p < 1000:
        pp = p * p
        while n % pp == 0:
            s *= p
            n //= pp
        p += 1 if p == 2 else 2
    r = isqrt(n)
    return (s * r, 1) if r * r == n else (s, n)


def _square_split(D):
    """D = s^2 * R with s a positive rational (the square part of the content). Polynomial square factors stay in
    R: sqrt(p^2 R) is |p| sqrt(R), and p may change sign inside a merged region, so p sqrt(R) would be wrong."""
    D = expand(D)
    if D.is_number():
        q = Fraction(D.to_python())
        if q == 0:
            return number(0), number(0)
        sgn = -1 if q < 0 else 1
        sn, rn = _int_square_part(abs(q).numerator)
        sd, rd = _int_square_part(abs(q).denominator)
        s = Fraction(sn, sd)
        return number(s), number(Fraction(sgn * rn, rd))
    fac = api.factor(D)
    s = number(1)
    R = number(1)
    for t in (list(fac.args) if fac.kind == "mul" else [fac]):
        if t.is_number():
            q = Fraction(t.to_python())
            sc, rc = _square_split(number(q))
            s = s * sc
            R = R * rc
        else:
            R = R * t
    return s, expand(R)


def _bound_expr(ref):
    pd, j = ref.pd, ref.j
    k = pd.level
    var = _VARS_FOR[id(pd)]
    d = pd.deg
    if k == 1 and d > 2:
        # a constant bound: the exact root (a root object, as Mathematica's Root[f, k]) instead of indexedRoot
        v = ref.eng.level1_value(pd.id, j)
        if v is not None:
            return _expr_of(v)
    if d <= 2:
        lc = ref.eng.core.coef_sign(ref.pre, pd.id, d) if k > 1 else _sgn(_eval_terms(pd.cof.get(d, ()), ()))
        if lc in (1, -1):
            key = (j, lc if d == 2 else 0)
            e = pd.bounds.get(key)
            if e is not None:
                return e
            cs = api.coefficients(pd.expr, var)
            try:
                if d == 1:
                    e = api.together(-cs.get(0, number(0)) / cs[1])
                else:
                    a, b, c = cs[2], cs.get(1, number(0)), cs.get(0, number(0))
                    s, R = _square_split(b * b - 4 * a * c)
                    sg = (1 if j == 2 else -1) * lc
                    if R.is_number() and R.to_python() == 0:
                        e = api.together(-b / (2 * a))
                    else:
                        e = api.together((-b + sg * s * api.sqrt(R)) / (2 * a))
            except Exception:  # noqa: BLE001
                e = None
            if e is not None:
                pd.bounds[key] = e
                return e
    return _INDEXED(pd.expr, var, number(j))


_BOUND_CACHE: dict = {}


_VARS_FOR: dict = {}


def _bound_of(ref):
    return Bound(ref.pd.expr, _VARS_FOR[id(ref.pd)], ref.j, ref)


def _pick(refs):
    return min(refs, key=lambda r: (r.pd.deg, len(r.pd.terms), r.j))


# ------------------------------------------------------------------------------------------------ formatting

def _register(eng):
    if len(_VARS_FOR) > 65536:
        _VARS_FOR.clear()
    for pd in eng.pds:
        _VARS_FOR[id(pd)] = eng.vars[pd.level - 1]


def _is_section(p):
    return p.loc and p.hic and p.lo is not None and p.lo is p.hi


def _symmetric(lo, hi):
    """lo = -hi (so that lo < v < hi is |v| < hi)."""
    try:
        return expand(lo + hi).is_number() and expand(lo + hi).to_python() == 0
    except Exception:  # noqa: BLE001
        return False


def _subst(b, subs):
    """The bound b with the rational values of outer section coordinates substituted, when that is not larger."""
    if not subs or not (free_symbols(b) & set(subs)):
        return b
    try:
        val = api.substitute(b, subs)
    except Exception:  # noqa: BLE001
        return b
    return val if api.leaf_count(val) <= api.leaf_count(b) else b


def _piece_cond(p, v, use_abs=False, subs=None):
    if _is_section(p):
        return api.eq(v, _subst(_bound_expr(_pick(p.lo)), subs))
    lo = _subst(_bound_expr(_pick(p.lo)), subs) if p.lo is not None else None
    hi = _subst(_bound_expr(_pick(p.hi)), subs) if p.hi is not None else None
    if use_abs and lo is not None and hi is not None and p.loc == p.hic and _symmetric(lo, hi):
        return (api.le if p.loc else api.lt)(api.modulus(v), hi)
    parts = []
    if lo is not None:
        parts.append((api.le if p.loc else api.lt)(lo, v))
    if hi is not None:
        parts.append((api.le if p.hic else api.lt)(v, hi))
    return api.and_(*parts) if parts else _TRUE()


def _is_true(e):
    return e.kind == "call" and e.name == "true"


def _point_value(p, vars_, k, fixed, eng):
    """The exact value of a section over a point (every outer coordinate fixed): the bound with the outer values
    substituted when that gives a closed form, else the exact sample."""
    ref = _pick(p.lo)
    b = _bound_expr(ref)
    if k == 0:
        return b
    # substitution keeps closed forms closed; with root objects among the outer values the exact sample is simpler
    if not (b.kind == "call" and b.name == "indexedRoot") and not any("root(" in str(f) for f in fixed[:k]):
        try:
            val = api.substitute(b, {vars_[i]: fixed[i] for i in range(k)})
            if not free_symbols(val):
                return val
        except Exception:  # noqa: BLE001
            pass
    pt = eng.exact_point(p.node) if p.node is not None else None
    if pt is None:
        return b
    return _expr_of(pt[k])


def _touching(p, q):
    """p ends where q starts, both open there, with the same inner description."""
    return (p.hi is not None and q.lo is not None and not p.hic and not q.loc and _refs_meet(p.hi, q.lo)
            and isinstance(p.sub, bool) == isinstance(q.sub, bool) and _compat(p.sub, q.sub))


def _nested(pieces, vars_, k=0, fixed=(), ne=True, use_abs=False, eng=None, subs=None):
    """Mathematica-style nested formula: the condition on the outer variable, then the alternatives for the inner
    ones. ``fixed`` holds the values of the outer coordinates while they are all sections (a point), so that the
    sections over it are written as values (``x == 1 && y == 0``); ``subs`` the rational values of outer sections,
    substituted into the inner bounds (``x == 0 && y < 0`` instead of ``y < -sqrt(-x^2)``). ``ne`` writes two open
    pieces that meet at one excluded point as ``x != c`` (Reduce style), ``use_abs`` symmetric bounds as
    ``|v| < c``."""
    v = vars_[k]
    subs = subs or {}
    items = []
    i = 0

    def inner(p, fx, sb):
        return _nested(p.sub, vars_, k + 1, fx, ne, use_abs, eng, sb)

    def merged(p, r):
        cond = _piece_cond(_Piece(p.lo, p.loc, r.hi, r.hic, p.sub), v, use_abs, subs)
        parts = [cond, api.ne(v, _subst(_bound_expr(_pick(p.hi)), subs))]
        if not isinstance(p.sub, bool):
            sub = inner(p, None, subs)
            if not _is_true(sub):
                parts.append(sub)
        return api.and_(*[c for c in parts if not _is_true(c)])

    while i < len(pieces):
        p = pieces[i]
        if ne and i + 1 < len(pieces) and _touching(p, pieces[i + 1]):
            items.append(merged(p, pieces[i + 1]))
            i += 2
            continue
        if ne and i + 2 < len(pieces) and _is_section(pieces[i + 1]):
            # open piece, a point, open piece: the two open ones as one x != c piece, the point on its own
            q, r = pieces[i + 1], pieces[i + 2]
            pr = _Piece(p.lo, p.loc, p.hi, False, p.sub)
            rq = _Piece(r.lo, False, r.hi, r.hic, r.sub)
            if (p.hi is not None and r.lo is not None and not p.hic and not r.loc and _refs_meet(p.hi, q.lo)
                    and _refs_meet(q.hi, r.lo) and isinstance(p.sub, bool) == isinstance(r.sub, bool)
                    and _compat(p.sub, r.sub)):
                items.append(merged(pr, rq))
                pieces = pieces[:i] + [q] + pieces[i + 3:]
                continue
        fx = None
        sb = subs
        if fixed is not None and _is_section(p) and eng is not None:
            val = _point_value(p, vars_, k, fixed, eng)
            c = api.eq(v, val)
            fx = tuple(fixed) + (val,)
            if val.kind == "number":
                sb = dict(subs)
                sb[v] = val
        else:
            c = _piece_cond(p, v, use_abs, subs)
            if _is_section(p) and c.kind == "call" and c.name == "eq":
                val = c.args[1] if c.args[0] == v else c.args[0]
                if val.kind == "number":
                    sb = dict(subs)
                    sb[v] = val
        if isinstance(p.sub, bool):
            items.append(c)
        else:
            sub = inner(p, fx, sb)
            items.append(sub if _is_true(c) else api.and_(c, sub))
        i += 1
    return api.or_(*items) if len(items) != 1 else items[0]


def _region_expr(pieces, vars_, nested, eng=None):
    """``nested=False``: cylindrical cells (CylindricalDecomposition); True: Reduce style (``!=``, ``|v| < c``)."""
    if isinstance(pieces, bool):
        return _TRUE() if pieces else _FALSE()
    if not pieces:
        return _FALSE()
    return _nested(pieces, vars_, 0, (), ne=nested, use_abs=nested, eng=eng)


# ------------------------------------------------------------------------------------------------ public API

def _vars(vars_):
    if not isinstance(vars_, (list, tuple)):
        vars_ = [vars_]
    out = []
    for v in vars_:
        v = api._as_expr(v)
        if not v.is_symbol():
            raise UsageError("cad: the variables must be symbols")
        out.append(v)
    if len(set(map(str, out))) != len(out):
        raise UsageError("cad: repeated variable")
    return out


def _trivial(F):
    return F.tree[0] == "const"


def _well_oriented(make):
    """Run ``make(use_ec, complete)``. An equational constraint that vanishes identically over a cell of positive
    dimension makes the reduced projection incomplete, so the computation is repeated with the full McCallum
    projection; if a McCallum projection factor vanishes identically there (the input is not well oriented), with
    the Collins-Hong projection, which is always complete."""
    for ec, complete in ((True, False), (False, False), (False, True)):
        if ec is False and not complete and getattr(_LAST, "ec", 0) is None:
            continue                  # no equational constraint was used: the full projection would fail the same way
        try:
            return make(ec, complete)
        except UnsupportedDomainError as ex:
            if complete or "not well oriented" not in str(ex):
                raise
    raise AssertionError("unreachable")


_LAST = threading.local()


def decompose(formula, vars_, *, equational=True) -> list:
    """The cylindrical algebraic decomposition of R^n adapted to the formula: a list of :class:`Cell` in
    index order, each with its truth value (the formula is constant on every cell)."""
    vs = _vars(vars_)
    n = len(vs)

    def make(ec, complete):
        eng = _Engine(formula, vs, use_ec=equational and ec, complete=complete)
        _register(eng)
        eng.core.build(n, False)
        return eng, eng.nodes_tree(n, prune=False)
    eng, roots = _well_oriented(make)
    cells = []

    def walk(nodes, path, levels):
        for i, nd in enumerate(nodes, 1):
            idx = path + (i,)
            if nd.kind == SECTION:
                b = _bound_of(_pick(nd.refs))
                lv = Level("section", b, b)
            else:
                lv = Level("sector", _bound_of(_pick(nd.lo)) if nd.lo else None,
                           _bound_of(_pick(nd.hi)) if nd.hi else None)
            if nd.children is None:
                dim = sum(1 for t in idx if t % 2)
                sample = tuple(_expr_of(v) for v in eng.exact_point(nd.id))
                cells.append(Cell(idx, dim, sample, tuple(levels + [lv]), bool(nd.truth)))
            else:
                walk(nd.children, idx, levels + [lv])
    walk(roots, (), [])
    return cells


def _prepare(formula, vs, quant, free_m, use_ec=True, complete=False):
    eng = _Engine(formula, vs, quant=quant, use_ec=use_ec, complete=complete)
    _register(eng)
    return eng


def cylindrical_decomposition(formula, vars_) -> Expr:
    """Mathematica's ``CylindricalDecomposition``: a disjunction of cylindrical cells (x1 in an interval, x2 between
    roots depending on x1, ...) equivalent to the formula over the reals. Adjacent equal cells are merged.

    >>> cylindrical_decomposition(parse("x^2 < 1"), [x])
    -1 < x && x < 1
    """
    vs = _vars(vars_)
    n = len(vs)
    F = _Formula(formula, vs)
    if _trivial(F):
        return _TRUE() if F.tree[1] else _FALSE()

    def make(ec, complete):
        eng = _prepare(F, vs, None, n, use_ec=ec, complete=complete)
        eng.core.build(n)
        return eng, eng.nodes_tree(n)
    eng, top = _well_oriented(make)
    _regions(top)
    return _region_expr(_merge_children(top), vs, nested=False, eng=eng)


def reduce_real(formula, vars_, *, exists=(), forall=(), free=None) -> Expr:
    """An equivalent quantifier-free formula over the reals, as Mathematica's ``Reduce``/``Resolve``.

    ``vars_`` are the free variables (all variables of the formula when ``exists``/``forall`` are empty);
    ``exists`` / ``forall`` are the quantified variables (the exists block is innermost, as written
    ``forall x exists y``), or give the prefix as a list of ``("exists" | "forall", [vars])`` pairs through
    :func:`resolve_real`. The result is ``true``/``false`` when there are no free variables.
    """
    prefix = []
    if forall:
        prefix.append(("forall", list(forall)))
    if exists:
        prefix.append(("exists", list(exists)))
    return _reduce(formula, vars_, prefix, free)


def resolve_real(formula, prefix=None, *, exists=(), forall=(), free=None) -> Expr:
    """Eliminate quantifiers over the reals. ``prefix`` is a list of ``("exists"|"forall", [vars])`` from the
    outermost quantifier inwards; ``exists=``/``forall=`` give a single block each (forall outside exists).
    ``free`` lists the free variables in the order of the decomposition (default: the other symbols, sorted).

    >>> resolve_real(parse("a*x^2 + b*x + c > 0"), forall=[x], free=[a, b, c])
    """
    pre = list(prefix or [])
    if not pre:
        if forall:
            pre.append(("forall", list(forall)))
        if exists:
            pre.append(("exists", list(exists)))
    qvars = [v for _q, vs in pre for v in _vars(vs)]
    if free is None:
        f = formula if not isinstance(formula, (str, list, tuple)) else api.and_(*formula) if isinstance(
            formula, (list, tuple)) else api.parse(formula)
        free = sorted([s for s in free_symbols(f) if str(s) not in {str(q) for q in qvars}], key=str)
    return _reduce(formula, free, pre, None)


def _reduce(formula, vars_, prefix, free):
    fv = _vars(vars_) if vars_ is not None and not (isinstance(vars_, (list, tuple)) and not vars_) else []
    quant = []
    qv = []
    for q, vs in prefix:
        for v in _vars(vs):
            qv.append(v)
            quant.append("E" if q.lower().startswith("e") else "A")
    allv = fv + qv
    if not allv:
        raise UsageError("cad: no variables")
    F = _Formula(formula, allv)
    if _trivial(F):
        return _TRUE() if F.tree[1] else _FALSE()
    m = len(fv)
    quants = [None] * m + quant

    def make(ec, complete):
        eng = _prepare(F, allv, quants, m, use_ec=ec, complete=complete)
        if m == 0:
            return eng, eng.core.decide_root()
        eng.core.build(m)
        return eng, eng.nodes_tree(m)
    eng, r = _well_oriented(make)
    if m == 0:
        return _TRUE() if r else _FALSE()
    _regions(r)
    return _region_expr(_merge_children(r), fv, nested=True, eng=eng)


def find_instance_real(formula, vars_, n=1) -> list:
    """Up to ``n`` witnesses ``{var: exact value}`` of the formula over the reals (lazy search; sector cells,
    hence rational coordinates, are tried first). An empty list proves that the formula has no real solution."""
    vs = _vars(vars_)
    F = _Formula(formula, vs)
    if _trivial(F):
        return [{v: number(0) for v in vs}] if F.tree[1] else []
    want = int(n)

    def make(ec, complete):
        eng = _prepare(F, vs, None, len(vs), use_ec=ec, complete=complete)
        return eng, eng.core.search(want)
    eng, leaves = _well_oriented(make)
    pts = [eng.exact_point(leaf) for leaf in leaves]
    for leaf in leaves:
        if len(pts) >= want:
            break
        pre = eng.exact_point(leaf)[:-1]
        for num, den in eng.core.more_points(leaf, want - len(pts)):
            pts.append(pre + (Fraction(int(num), int(den)),))
    return [{v: _expr_of(x) for v, x in zip(vs, pt)} for pt in pts[:want]]


def solve_always(eqs, vars_, params=None):
    """Values of the parameters for which the equations hold identically in ``vars`` (Mathematica ``SolveAlways``):
    all coefficients of the polynomials in ``vars`` vanish. Returns a list of dicts parameter -> value (the
    solutions of the coefficient system; over the complexes, as Mathematica)."""
    from .solve import solve
    vs = _vars(vars_)
    if isinstance(eqs, Expr) and eqs.kind == "call" and eqs.name == "and":
        eqs = list(eqs.args)
    elif not isinstance(eqs, (list, tuple)):
        eqs = [eqs]
    conds = []
    for e in eqs:
        e = api._as_expr(e)
        p = expand(e.args[0] - e.args[1]) if e.kind == "call" and e.name == "eq" else expand(e)
        for c in api.coefficients(p, vs).values():
            if not (c.is_number() and c.to_python() == 0):
                conds.append(c)
    if params is None:
        ps = set()
        for c in conds:
            ps |= set(free_symbols(c))
        params = sorted(ps - set(vs), key=str)
    params = _vars(params)
    if not conds:
        return [{}]
    if not params:
        return [{}] if all(c.is_number() and c.to_python() == 0 for c in conds) else []
    sol = solve(conds, params)
    return sol.exact() if hasattr(sol, "exact") else sol


# ------------------------------------------------------------------------------------------------ scripts

def script_builtins() -> dict:
    """camelCase names for .ws scripts: ``cylindricalDecomposition(f, [x, y])``,
    ``resolve(f, [[“forAll”, [x]], [“exists”, [y]]])`` (free variables sorted), ``solveAlways(eqs, [x])``."""
    from .calculus import Equation

    def lst(v):
        return list(v) if isinstance(v, (list, tuple)) else [v]

    def fm(f):
        """Script values as formulas: ``a = b`` is an Equation, a list is a conjunction."""
        if isinstance(f, Equation):
            return api.eq(api._as_expr(f.lhs), api._as_expr(f.rhs))
        if isinstance(f, (list, tuple)):
            return api.and_(*[fm(g) for g in f])
        return f

    def resolve(f, prefix, free=None):
        pre = [(str(q).strip('"'), lst(vs)) for q, vs in prefix]
        return resolve_real(fm(f), pre, free=None if free is None else lst(free))

    return {
        "cylindricalDecomposition": lambda f, vs: cylindrical_decomposition(fm(f), lst(vs)),
        "resolve": resolve,
        "solveAlways": lambda eqs, vs, *rest: solve_always([fm(e) for e in lst(eqs)], lst(vs)),
    }


SCRIPT_FUNCTIONS = script_builtins()
