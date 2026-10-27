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

* *Projection* (McCallum, "An improved projection operation for cylindrical algebraic decomposition of
  three-dimensional space", J. Symbolic Comput. 5, 1988, and "An improved projection operation for CAD", 1998:
  leading coefficients, discriminants, resultants, order-invariance instead of Collins' subresultant coefficients),
  with the treatment of vanishing leading coefficients of C. W. Brown, "Improved projection for cylindrical
  algebraic decomposition", J. Symbolic Comput. 32 (2001): a polynomial contributes the irreducible factors of its
  coefficients from the leading one down to the first constant, so it is never identically zero on a cell and its
  reducta are covered by the discriminant. Every set is a set of irreducible, primitive, pairwise distinct
  (up to sign) factors of Z[x1..xk] (FLINT factorisation), so the projection never contains a repeated factor.
  Lazard's projection with the valuation-based lifting of Brown and McCallum ("On Lazard's valuation and CAD
  construction", 2019/2020) is the alternative that avoids the coefficient chains; it is not needed here because
  the coefficient chain makes nullification impossible and the output is verified by sampling in the tests.
* *Equational constraints* (S. McCallum, "On projection in CAD-based quantifier elimination with equational
  constraints", ISSAC 1999): when the formula is a conjunction containing an equation f = 0 with f irreducible
  and involving the last variable, the first projection keeps only the coefficients and the discriminant of f
  and the resultants res(f, g) with the other polynomials g (no res(g, h)).
* *Lifting.* Sample points are exact: tuples of rationals and algebraic numbers (FLINT ``qqbar`` through
  ``AlgNum``, the ``root`` objects of ``algebraic.py``). Over a rational point the real roots of a projection
  polynomial are those of its irreducible factors (``AlgNum.all_roots``). Over a point with algebraic coordinates
  the coefficients are algebraic numbers: a primitive element theta (``numberfield.primitive_element``) gives the
  norm Res_t(h(t), g(t, u)) (Trager's device), the real roots of its irreducible factors are the candidates, and
  each is verified exactly by qqbar arithmetic (also giving its multiplicity). Roots of different polynomials
  are compared and identified exactly. Sector samples are the simplest rationals between consecutive roots.
  This is the exact-arithmetic variant; A. Strzebonski's validated numerics ("Cylindrical algebraic
  decomposition using validated numerics", J. Symbolic Comput. 41, 2006, Mathematica's own method) and his local
  projections ("Cylindrical decomposition of semialgebraic sets using local projections", 2016) are faster for
  higher degrees and are the natural follow-ups (open item).
* *Quantifier elimination.* Collins and Hong, "Partial cylindrical algebraic decomposition for quantifier
  elimination", J. Symbolic Comput. 12 (1991): the free variables come first, the quantified ones are lifted
  lazily and the search stops at the first witness of an exists (the first counterexample of a forall), so
  the stacks above most cells are never built completely. ``find_instance_real`` is the same lazy search.
* *Simplification of the output.* Adjacent cells of a stack whose descriptions are equal (the same bounding
  roots, compared by polynomial and root number, also across a section that degenerates, such as the
  ends -1 and 1 of the disc) are merged into one interval, giving ``-1 <= x <= 1`` and ``x < -1 || x > 1``.
  Cells are *not* merged when their bounding functions differ.
* Reimplemented from the papers; no QEPCAD, Redlog or SyNRAC code was consulted. G. E. Collins, "Quantifier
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
    if isinstance(v, Fraction):
        return number(v)
    from .algebraic import from_algnum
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
    """A projection polynomial with its coefficient lists prepared for evaluation."""

    __slots__ = ("expr", "key", "level", "deg", "terms", "cof", "id")

    def __init__(self, expr, key, vars_):
        self.expr, self.key = expr, key
        d = api.coefficients(expr, list(vars_))
        self.terms = [(tuple(k), _fr(c)) for k, c in d.items()]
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
    """The root number ``j`` (with multiplicity, from 1) of the projection polynomial ``pd`` over the point ``pre``."""
    __slots__ = ("pd", "j", "pre")

    def __init__(self, pd, j, pre):
        self.pd, self.j, self.pre = pd, j, pre

    def same(self, o):
        return self.pd.key == o.pd.key and self.j == o.j


class _Node:
    __slots__ = ("kind", "val", "refs", "lo", "hi", "lov", "hiv", "zk", "children", "truth", "region", "pre", "pos")

    def __init__(self, kind, val):
        self.kind, self.val = kind, val
        self.refs = self.lo = self.hi = None
        self.lov = self.hiv = None
        self.zk = frozenset()
        self.children = None
        self.truth = None
        self.region = None


class _Piece:
    __slots__ = ("lo", "loc", "hi", "hic", "sub")

    def __init__(self, lo, loc, hi, hic, sub):
        self.lo, self.loc, self.hi, self.hic, self.sub = lo, loc, hi, hic, sub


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
        pieces.append(_Piece(lo, loc, hi, hic, src.region))
        i = j + 1
    return pieces


# ------------------------------------------------------------------------------------------------ engine

class _Engine:
    def __init__(self, formula, vars_, quant=None, use_ec=True):
        self.vars = list(vars_)
        self.n = len(self.vars)
        self.F = _Formula(formula, self.vars)
        self.quant = quant or ["E"] * self.n          # quantifier of each variable beyond the free ones
        self.P: list = [[] for _ in range(self.n + 2)]
        self._seen: set = set()
        self.atom_factors = []
        self.cp = [_Poly(p, str(p), self.vars) if not p.is_number() else None for p in self.F.polys]
        self.stats = {"stacks": 0, "roots_alg": 0}
        self._project(use_ec)

    # ---- projection
    def _level(self, f):
        lev = 0
        for i, v in enumerate(self.vars):
            if api.degree(f, v) > 0:
                lev = i + 1
        return lev

    def _add(self, f, store):
        if f.is_number():
            return
        g, key = _canon(f)
        if key in self._seen:
            return
        self._seen.add(key)
        lev = self._level(g)
        if lev == 0:
            return
        pd = _Poly(g, key, self.vars)
        self.P[lev].append(pd)
        store.append(pd)

    def _add_factors(self, e, store):
        if e.is_number():
            return
        for base, _ex in _factor_list(e):
            self._add(base, store)

    def _project(self, use_ec):
        n = self.n
        for p in self.F.polys:
            fl = []
            if not p.is_number():
                for base, _e in _factor_list(p):
                    self._add(base, fl)
                    # factors seen before are also factors of this atom
                self.atom_factors.append(None)
            else:
                self.atom_factors.append(None)
        # atom -> keys of its irreducible factors (to know which vanish at a section)
        self.atom_keys = []
        for p in self.F.polys:
            keys = set()
            if not p.is_number():
                for base, _e in _factor_list(p):
                    keys.add(_canon(base)[1])
            self.atom_keys.append(frozenset(keys))
        ec = self._pick_ec() if use_ec and all(q == "E" for q in self.quant) else None
        self.ec = ec
        for k in range(n, 1, -1):
            xk = self.vars[k - 1]
            polys = list(self.P[k])
            new: list = []
            ecs = [f for f in polys if ec is not None and k == n and f.key == ec]
            for f in polys:
                if ecs and f is not ecs[0]:
                    continue
                cs = api.coefficients(f.expr, xk)
                for j in sorted(cs, reverse=True):
                    c = cs[j]
                    if c.is_number():
                        break
                    self._add_factors(c, new)
                if f.deg >= 2:
                    self._add_factors(api.discriminant(f.expr, xk), new)
            if ecs:
                e0 = ecs[0]
                for g in polys:
                    if g is not e0:
                        self._add_factors(api.resultant(e0.expr, g.expr, xk), new)
            else:
                for i in range(len(polys)):
                    for j in range(i + 1, len(polys)):
                        self._add_factors(api.resultant(polys[i].expr, polys[j].expr, xk), new)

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

    # ---- lifting
    def stack(self, k, pre):
        """The cells of the stack over the point ``pre`` (k-1 exact values) at level k."""
        self.stats["stacks"] += 1
        entries = []
        nullified = set()
        for pd in self.P[k]:
            cs = [_eval_terms(pd.cof.get(j, ()), pre) for j in range(pd.deg + 1)]
            if not all(isinstance(c, Fraction) for c in cs):
                self.stats["roots_alg"] += 1
            roots = _uni_roots(cs)
            if roots is None:
                nullified.add(pd.key)
                continue
            j = 1
            for v, m in roots:
                entries.append((v, pd, j, m))
                j += m
        entries.sort(key=lambda t: _KEY(t[0]))
        groups = []
        for v, pd, j, m in entries:
            if groups and _cmp(groups[-1][0], v) == 0:
                groups[-1][1].extend(_Ref(pd, j + i, pre) for i in range(m))
            else:
                groups.append((v, [_Ref(pd, j + i, pre) for i in range(m)]))
        nodes = []
        prev = None
        for v, refs in groups:
            s = _Node(SECTOR, _between(prev, v))
            s.lov, s.hiv = prev, v
            nodes.append(s)
            t = _Node(SECTION, v)
            t.refs = refs
            t.zk = frozenset(r.pd.key for r in refs) | frozenset(nullified)
            nodes.append(t)
            prev = v
        s = _Node(SECTOR, _between(prev, None))
        s.lov, s.hiv = prev, None
        nodes.append(s)
        for i in range(0, len(nodes), 2):
            if i > 0:
                nodes[i].lo = nodes[i - 1].refs
            if i + 1 < len(nodes):
                nodes[i].hi = nodes[i + 1].refs
        if nullified:
            for nd in nodes:
                nd.zk = nd.zk | frozenset(nullified)
        return nodes

    def truth_at(self, sample, zeros):
        """Truth value of the quantifier-free formula at an exact point; ``zeros`` are the keys of
        projection polynomials known to vanish there."""
        cache = {}

        def sign(i):
            if i in cache:
                return cache[i]
            p = self.F.polys[i]
            if p.is_number():
                s = _sgn(_fr(p))
            elif self.atom_keys[i] & zeros:
                s = 0
            else:
                s = _sgn(_eval_terms(self.cp[i].terms, sample))
            cache[i] = s
            return s

        def ev(t):
            h = t[0]
            if h == "atom":
                return _TEST[t[2]](sign(t[1]))
            if h == "const":
                return t[1]
            if h == "and":
                return all(ev(s) for s in t[1])
            return any(ev(s) for s in t[1])
        return ev(self.F.tree)

    def decide(self, k, pre, zeros):
        """Truth of the quantified remainder over the point ``pre`` of the first k variables."""
        if k == self.n:
            return self.truth_at(pre, zeros)
        q = self.quant[k]
        nodes = self.stack(k + 1, pre)
        order = nodes[0::2] + nodes[1::2]
        for nd in order:
            t = self.decide(k + 1, pre + (nd.val,), zeros | nd.zk)
            if q == "E" and t:
                return True
            if q == "A" and not t:
                return False
        return q == "A"

    def build(self, k, pre, zeros, m):
        """The tree of the first m levels; leaves at level m carry the truth of the quantified remainder."""
        nodes = self.stack(k, pre)
        for nd in nodes:
            z = zeros | nd.zk
            p2 = pre + (nd.val,)
            nd.pre = p2
            if k == m:
                nd.truth = self.decide(k, p2, z)
                nd.region = nd.truth
            else:
                nd.children = self.build(k + 1, p2, z, m)
                nd.region = _merge_children(nd.children)
        return nodes

    def search(self, k, pre, zeros, want, out):
        """Collect up to ``want`` true full-dimensional-first witnesses (tuples of exact values)."""
        if len(out) >= want:
            return
        nodes = self.stack(k, pre)
        order = nodes[0::2] + nodes[1::2]
        for nd in order:
            z = zeros | nd.zk
            if k == self.n:
                if self.truth_at(pre + (nd.val,), z):
                    out.append(pre + (nd.val,))
                    if nd.kind == SECTOR:     # more points of the same interval
                        extra = want - len(out)
                        lo, hi = nd.lov, nd.hiv
                        a = nd.val
                        for i in range(extra):
                            a = _between(a, hi) if hi is not None or True else a
                            if hi is not None and _cmp(a, hi) >= 0:
                                break
                            out.append(pre + (a,))
            else:
                self.search(k + 1, pre + (nd.val,), z, want, out)
            if len(out) >= want:
                return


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

def _square_split(D):
    """D = s^2 * R with s a positive rational (the square part of the content). Polynomial square factors stay in
    R: sqrt(p^2 R) is |p| sqrt(R), and p may change sign inside a merged region, so p sqrt(R) would be wrong."""
    D = expand(D)
    if D.is_number():
        q = Fraction(D.to_python())
        if q == 0:
            return number(0), number(0)
        sgn = -1 if q < 0 else 1
        n, d = abs(q).numerator, abs(q).denominator
        sn, sd = isqrt(n), isqrt(d)
        s = Fraction(1)
        rn, rd = n, d
        for p in range(2, 1000):
            while rn % (p * p) == 0:
                s *= p
                rn //= p * p
            while rd % (p * p) == 0:
                s /= p
                rd //= p * p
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
    pd, j, pre = ref.pd, ref.j, ref.pre
    k = pd.level
    xk = pd.xk if hasattr(pd, "xk") else None
    var = _VARS_FOR[id(pd)]
    cs = api.coefficients(pd.expr, var)
    d = pd.deg
    if k == 1 and d > 2:
        # a constant bound: the exact root (a root object, as Mathematica's Root[f, k]) instead of indexedRoot
        roots = _uni_roots([_eval_terms(pd.cof.get(i, ()), ()) for i in range(d + 1)])
        vals = [v for v, m in roots for _ in range(m)]
        if roots is not None and j <= len(vals):
            return _expr_of(vals[j - 1])
    lc_here = _eval_terms(pd.cof.get(d, ()), pre)
    if d <= 2 and not _is_zero(lc_here):
        key = (pd.expr, j, _sgn(lc_here) if d == 2 else 0)
        if key in _BOUND_CACHE:
            return _BOUND_CACHE[key]
        try:
            if d == 1:
                e = api.together(-cs.get(0, number(0)) / cs[1])
            else:
                a, b, c = cs[2], cs.get(1, number(0)), cs.get(0, number(0))
                s, R = _square_split(b * b - 4 * a * c)
                sg = (1 if j == 2 else -1) * _sgn(lc_here)
                if R.is_number() and R.to_python() == 0:
                    e = api.together(-b / (2 * a))
                else:
                    e = api.together((-b + sg * s * api.sqrt(R)) / (2 * a))
        except Exception:  # noqa: BLE001
            e = None
        if e is not None:
            if len(_BOUND_CACHE) > 4096:
                _BOUND_CACHE.clear()
            _BOUND_CACHE[key] = e
            return e
    return _INDEXED(pd.expr, var, number(j))


_BOUND_CACHE: dict = {}


_VARS_FOR: dict = {}


def _bound_of(ref):
    return Bound(ref.pd.expr, _VARS_FOR[id(ref.pd)], ref.j, ref)


def _pick(refs):
    return min(refs, key=lambda r: (r.pd.deg, len(r.pd.key), r.j))


# ------------------------------------------------------------------------------------------------ formatting

def _register(eng):
    for lev in eng.P:
        for pd in lev:
            _VARS_FOR[id(pd)] = eng.vars[pd.level - 1]


def _piece_cond(p, v, nice_ne=False):
    if p.loc and p.hic and p.lo is not None and p.hi is not None and _refs_meet(p.lo, p.hi) and \
            all(a.same(b) for a, b in zip(sorted(p.lo, key=lambda r: r.j), sorted(p.lo, key=lambda r: r.j))) and \
            p.lo is p.hi:
        return api.eq(v, _bound_expr(_pick(p.lo)))
    parts = []
    if p.lo is not None:
        b = _bound_expr(_pick(p.lo))
        parts.append((api.le if p.loc else api.lt)(b, v))
    if p.hi is not None:
        b = _bound_expr(_pick(p.hi))
        parts.append((api.le if p.hic else api.lt)(v, b))
    return api.and_(*parts) if parts else _TRUE()


def _flat_cells(pieces, vars_, k=0):
    """Disjuncts (lists of conditions) of a region."""
    out = []
    for p in pieces:
        c = _piece_cond(p, vars_[k])
        if isinstance(p.sub, bool):
            out.append([c])
        else:
            for rest in _flat_cells(p.sub, vars_, k + 1):
                out.append([c] + rest)
    return out


def _is_true(e):
    return e.kind == "call" and e.name == "true"


def _nested(pieces, vars_, k=0):
    """Reduce-style nested formula: grouped by the condition on the outer variable."""
    # pieces with the same sub-description and touching an excluded single point -> x != c
    items = []
    i = 0
    while i < len(pieces):
        p = pieces[i]
        if i + 1 < len(pieces):
            q = pieces[i + 1]
            if (p.hi is not None and q.lo is not None and not p.hic and not q.loc and p.hi is not None
                    and _refs_meet(p.hi, q.lo) and isinstance(p.sub, bool) == isinstance(q.sub, bool)
                    and _compat(p.sub, q.sub)):
                # two touching open pieces: merge to != when this removes a single point
                r = _Piece(p.lo, p.loc, q.hi, q.hic, p.sub)
                cond = _piece_cond(r, vars_[k])
                ne = api.ne(vars_[k], _bound_expr(_pick(p.hi)))
                sub = _True_or(_nested(p.sub, vars_, k + 1) if not isinstance(p.sub, bool) else None)
                parts = []
                if p.lo is not None:
                    parts.append(api.lt(_bound_expr(_pick(p.lo)), vars_[k]) if not p.loc else
                                 api.le(_bound_expr(_pick(p.lo)), vars_[k]))
                if q.hi is not None:
                    parts.append(api.lt(vars_[k], _bound_expr(_pick(q.hi))) if not q.hic else
                                 api.le(vars_[k], _bound_expr(_pick(q.hi))))
                parts.append(ne)
                items.append(api.and_(*(parts + ([] if sub is None or _is_true(sub) else [sub]))))
                i += 2
                continue
        c = _piece_cond(p, vars_[k])
        if isinstance(p.sub, bool):
            items.append(c)
        else:
            sub = _nested(p.sub, vars_, k + 1)
            items.append(sub if _is_true(c) else api.and_(c, sub))
        i += 1
    return api.or_(*items) if len(items) != 1 else items[0]


def _True_or(x):
    return x


def _region_expr(pieces, vars_, nested):
    if isinstance(pieces, bool):
        return _TRUE() if pieces else _FALSE()
    if not pieces:
        return _FALSE()
    if nested:
        return _nested(pieces, vars_)
    cells = _flat_cells(pieces, vars_)
    return api.or_(*[api.and_(*c) for c in cells]) if len(cells) != 1 else api.and_(*cells[0])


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


def decompose(formula, vars_, *, equational=True) -> list:
    """The cylindrical algebraic decomposition of R^n adapted to the formula: a list of :class:`Cell` in
    index order, each with its truth value (the formula is constant on every cell)."""
    vs = _vars(vars_)
    eng = _Engine(formula, vs, use_ec=equational)
    _register(eng)
    n = len(vs)
    roots = eng.build(1, (), frozenset(), n)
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
                cells.append(Cell(idx, dim, tuple(_expr_of(v) for v in nd.pre), tuple(levels + [lv]), bool(nd.truth)))
            else:
                walk(nd.children, idx, levels + [lv])
    walk(roots, (), [])
    return cells


def _prepare(formula, vs, quant, free_m, use_ec=True):
    eng = _Engine(formula, vs, quant=quant, use_ec=use_ec)
    _register(eng)
    return eng


def cylindrical_decomposition(formula, vars_) -> Expr:
    """Mathematica's ``CylindricalDecomposition``: a disjunction of cylindrical cells (x1 in an interval, x2 between
    roots depending on x1, ...) equivalent to the formula over the reals. Adjacent equal cells are merged.

    >>> cylindrical_decomposition(parse("x^2 < 1"), [x])
    -1 < x && x < 1
    """
    vs = _vars(vars_)
    eng = _prepare(formula, vs, None, len(vs))
    if _trivial(eng.F):
        return _TRUE() if eng.F.tree[1] else _FALSE()
    roots = eng.build(1, (), frozenset(), len(vs))
    return _region_expr(_merge_children(roots), vs, nested=False)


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
    eng = _prepare(formula, allv, [None] * len(fv) + quant, len(fv))
    m = len(fv)
    if _trivial(eng.F):
        return _TRUE() if eng.F.tree[1] else _FALSE()
    if m == 0:
        return _TRUE() if eng.decide(0, (), frozenset()) else _FALSE()
    roots = eng.build(1, (), frozenset(), m)
    return _region_expr(_merge_children(roots), fv, nested=True)


def find_instance_real(formula, vars_, n=1) -> list:
    """Up to ``n`` witnesses ``{var: exact value}`` of the formula over the reals (lazy search; sector cells,
    hence rational coordinates, are tried first). An empty list proves that the formula has no real solution."""
    vs = _vars(vars_)
    eng = _prepare(formula, vs, None, len(vs))
    if _trivial(eng.F):
        return [{v: number(0) for v in vs}] if eng.F.tree[1] else []
    out: list = []
    eng.search(1, (), frozenset(), int(n), out)
    return [{v: _expr_of(x) for v, x in zip(vs, pt)} for pt in out]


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
