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

* *Projection* (C++, ``cpp/cad/project.cpp`` on FLINT ``fmpz_mpoly``): Lazard's projection (D. Lazard, "An
  improved projection for cylindrical algebraic decomposition", Algebraic Geometry and its Applications, 1994;
  validity proved by S. McCallum, A. Parusinski and L. Paunescu, "Validity proof of Lazard's method for CAD
  construction", J. Symbolic Comput. 92, 2019): leading coefficients, trailing coefficients (the lowest nonzero
  coefficient in the main variable), discriminants and pairwise resultants. The trailing coefficient is left out for a
  polynomial with a constant coefficient, which vanishes identically nowhere (C. W. Brown and S. McCallum,
  "Enhancements to Lazard's method for cylindrical algebraic decomposition", CASC 2020). Every set is a set of
  irreducible, primitive, pairwise distinct factors of Z[x1..xk]. Unlike McCallum's projection ("An improved
  projection operation for cylindrical algebraic decomposition", 1988/1998, used up to wave 6 with C. W. Brown's
  coefficient chains, J. Symbolic Comput. 32, 2001, and the Collins-Hong projection as a fallback) it needs no
  well-orientedness: a polynomial may vanish identically over a cell of any dimension.
* *Lazard lifting.* Over a sample where a projection polynomial below the last level vanishes identically, its
  *Lazard residue* is lifted instead: differentiate in x_i while the polynomial still vanishes identically after
  x_1..x_i are substituted (the orders are the lex-least valuation, S. McCallum and H. Hong, "On Lazard's valuation
  and CAD construction", arXiv 1501.06563); over the cell the valuation is constant, so the real roots of the
  derivative are the sections there (written ``indexedRoot`` of the derivative). At the last level a vanishing
  polynomial is just zero.
* *Equational constraints* (S. McCallum, ISSAC 1999; for Lazard's projection J. H. Davenport, A. S. Nair,
  G. K. Sankaran and A. K. Uncu, "Lazard-style CAD and equational constraints", ISSAC 2023): when the formula is a
  conjunction containing an equation f = 0 with f irreducible and involving the last variable, the first projection
  keeps only PL(f) and the resultants res(f, g) with the other polynomials g (no res(g, h)), and only f is lifted at
  the last level: every cell there is truth-invariant (false off f = 0, constant on its sections). Over a point where
  f vanishes identically every polynomial is lifted; if f vanishes identically over a cell of positive dimension (a
  curtain) the computation is repeated with the full projection. An equation with a constant coefficient in the last
  variable (no curtain possible) is preferred.
* *Cylindrical algebraic coverings* (C++, ``cpp/cad/cover.cpp``; E. Abraham, J. H. Davenport, M. England and
  G. Kremer, "Deciding the consistency of non-linear real arithmetic constraints with a conflict driven search using
  cylindrical algebraic coverings", J. Log. Algebr. Methods Program. 119, 2021; quantifiers and Boolean structure as
  in J. Nalbach and G. Kremer, "Extensions of the cylindrical algebraic covering method for quantifiers", arXiv
  2411.03070): closed formulas (``resolve``/``reduce_real`` without free variables) and single witnesses
  (``find_instance_real`` with ``n=1``) are decided without a full projection. Samples are extended one variable at a
  time; an answer below comes back with intervals whose characterisation (discriminants, required coefficients,
  resultants of the bounding polynomials) generalises it to an interval around the sample, until an existential
  level finds a true interval, a universal one a false interval, or the intervals cover R. Roots over algebraic
  samples use validated numerics (Newton inclusion, a double root located by the first subresultant, equal roots of
  two polynomials decided by their resultant and S_1; exact roots only through norms matched to isolating balls).
  McCallum's theory needs projection factors that do not vanish identically over a sample: there the search is
  repeated once with generic samples, and then the Lazard CAD decides (also when a stack needs exact arithmetic).
* *Linear equations* in the innermost existential block with a constant coefficient are solved and substituted
  first (exists y (c y + r = 0 and phi) is phi[y = -r/c]), as Mathematica's Reduce does.
* *Virtual substitution* (V. Weispfenning, "The complexity of linear problems in fields", J. Symbolic Comput. 5,
  1988, and "Quantifier elimination for real algebra -- the quadratic case and beyond", AAECC 8, 1997; R. Loos and
  V. Weispfenning, "Applying linear quantifier elimination", Comput. J. 36, 1993; test points as in M. Kosta, "New
  concepts for real quantifier elimination by virtual substitution", PhD thesis, Saarland 2016): when every atom has
  degree <= 2 in a variable of an existential block, exists x phi is the disjunction of phi[x // t] over the test
  points t (-oo, the roots of the equations and weak inequalities, the roots + epsilon of the strict ones; only the
  roots of one equation when phi is a conjunction with an equation: Gauss), each with its guard, square roots and
  infinitesimals substituted virtually. The answer is simplified as in A. Dolzmann and T. Sturm, "Simplification of
  quantifier-free formulae over ordered fields", J. Symbolic Comput. 24, 1997 (atoms on irreducible factors, sign
  sets of one polynomial merged, context simplification, equations substituted, absorption). It is used for two
  existential variables under an equation with a parametric coefficient (a x + b y = 1: the decomposition over the
  free variables is large there) and for one existential variable when the answer is short; the answer is not
  cylindrical (``1 < a^2 + b^2``), like Mathematica's Resolve.
* *Time limits.* A FLINT resultant cannot be interrupted, and in the last projection steps one can take minutes;
  larger resultants and discriminants use the modular method of Collins or the subresultant chain, which check the
  deadline between steps (``cpp/cad/resultant.cpp``), and a factorisation whose estimated time exceeds the time left
  fails at once with ``E_BUDGET_TIME``.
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
  the stacks above most cells are never built completely. ``find_instance_real`` with several witnesses is the same
  lazy search (one witness and closed formulas: the covering above).
* *Simplification of the output.* Adjacent cells of a stack whose descriptions are equal (the same bounding
  roots, compared by polynomial and root number, also across a section that degenerates, such as the
  ends -1 and 1 of the disc) are merged into one interval, giving ``-1 <= x <= 1`` and ``x < -1 || x > 1``.
  Cells are *not* merged when their bounding functions differ. The result is nested as Mathematica's
  (``0 < x < 1 && (y == f || y == g)``); a section over a point is written as its exact value (``x == 1 && y == 0``),
  rational section values are substituted into the inner bounds; quantifier elimination answers are in Reduce style
  (``abs(a) <= c`` for symmetric bounds, ``a != c`` for two open pieces around a point).
* Reimplemented from the papers; no QEPCAD, Redlog, SyNRAC, Tarski or libpoly code was consulted (for the coverings
  only a summary of the structure of cvc5's BSD-licensed module, no code). G. E. Collins, "Quantifier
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
import weakref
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


def _fr(e):
    return Fraction(e.to_python())


class _Poly:
    """A projection polynomial with its coefficient lists prepared for evaluation; ``cz`` (factors of the
    coefficients of the chain), ``disc`` (factors of the discriminant) and ``lifted`` are the projection data the
    lifting engine uses."""

    __slots__ = ("_expr", "key", "level", "deg", "terms", "cof", "id", "cz", "disc", "lifted", "vars", "bounds")

    def __init__(self, expr, key, vars_, terms=None, level=None):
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
        if level is not None:
            lev = level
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


def _core_inputs(F, vs):
    """(atom polynomials as term lists, atom specs (polynomial, operator), formula tree) for the C++ engines."""
    n = len(vs)
    atoms = []
    for p in F.polys:
        if p.is_number():
            q = _fr(p)
            atoms.append([((0,) * n, f"{q.numerator}/{q.denominator}")])
            continue
        terms = []
        for k, c in api.coefficients(p, vs).items():
            q = _fr(c)
            terms.append((tuple(k), f"{q.numerator}/{q.denominator}"))
        atoms.append(terms)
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
    return atoms, specs, tree


def _cover(F, vs, quant, witness=False):
    """The cylindrical algebraic covering (C++ ``cad_cover``): (truth, witness values or None, stats); None when the
    covering cannot generalise a sample (a polynomial vanishes identically there) and the CAD must decide."""
    atoms, specs, tree = _core_inputs(F, vs)
    try:
        truth, wit, stats = _core.cad_cover(len(vs), atoms, specs, tree, [_QCODE[q] for q in quant], witness)
    except UnsupportedDomainError as ex:
        if "covering failed" not in str(ex):
            raise
        return None
    pts = None
    if witness and truth and wit:
        pts = tuple(Fraction(int(w[1]), int(w[2])) if w[0] == 0 else _norm(w[1]) for w in wit)
    return bool(truth), pts, stats


class _Engine:
    """Projection and lifting in C++ (``CadEngine``); exact fallbacks and Lazard residues in Python."""

    def __init__(self, formula, vars_, quant=None, use_ec=True):
        self.vars = list(vars_)
        self.n = len(self.vars)
        self.F = formula if isinstance(formula, _Formula) else _Formula(formula, self.vars)
        self.quant = quant or ["E"] * self.n          # quantifier of each variable beyond the free ones
        self.P: list = [[] for _ in range(self.n + 2)]
        self.pds: list = []
        self._exact: dict = {}
        self._info: dict = {}
        # an equational constraint makes every cell of the last level truth-invariant (false off the equation,
        # constant on its sections), which is all that both decomposition and quantifier elimination need
        self.use_ec = use_ec
        self._project_core()

    # ---- Lazard projection and lifting in C++
    def _project_core(self):
        F = self.F
        vs = list(self.vars)
        atoms, specs, tree = _core_inputs(F, vs)
        ec_cand = [t[1] for t in F.conjuncts() if t[0] == "atom" and t[2] == "=="] if self.use_ec else []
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
        # the C++ engine holds the callbacks; through a weak reference, or the cycle engine -> callback -> engine
        # (invisible to Python's collector) would keep every engine and its cells alive
        ref = weakref.ref(self)
        self.core.set_callbacks(lambda n, p: ref()._exact_stack(n, p), lambda n, p: ref()._exact_sign(n, p),
                                lambda n, p: ref()._lazard(n, p))

    def sync(self):
        """Python views of the Lazard residues the lifting added to the polynomial list."""
        m = self.core.num_polys()
        while len(self.pds) < m:
            i = len(self.pds)
            level, terms = self.core.poly_terms(i)
            pd = _Poly(None, ("lazard", i), self.vars, [(tuple(ex), Fraction(int(c))) for ex, c in terms], level)
            pd.id = i
            pd.lifted = True
            self.pds.append(pd)
            self.P[level].append(pd)
            _VARS_FOR[id(pd)] = self.vars[level - 1]

    def _pd(self, pid):
        if pid >= len(self.pds):
            self.sync()
        return self.pds[pid]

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
            pd = self._pd(pid)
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
            pd = self._pd(pid)
            roots = _uni_roots([_eval_terms(pd.cof.get(i, ()), pre) for i in range(pd.deg + 1)])
            out.append(None if roots is None else [(_a(v), m) for v, m in roots])
        return out

    def _exact_sign(self, node, pid):
        pre = self.exact_point(node)
        return _sgn(_eval_terms(self._pd(pid).terms, pre))

    def _lazard(self, node, pid):
        """The Lazard residue of the projection polynomial pid, which vanishes identically over the sample of node
        (x_1..x_(k-1) = a): for i = 1..k-1, differentiate in x_i while the polynomial vanishes identically after
        x_1..x_i = a_1..a_i are substituted (the order of vanishing in x_i - a_i is the i-th component of the lex-least
        valuation, and the residue there is the derivative divided by a factorial). Terms over x_1..x_k with integer
        coefficients."""
        pd = self._pd(pid)
        k = pd.level
        pre = self.exact_point(node)
        g = {ex[:k]: c for ex, c in pd.terms}
        for i in range(k - 1):
            while True:
                groups: dict = {}
                for ex, c in g.items():
                    groups.setdefault(ex[i + 1:], []).append((ex[:i + 1], c))
                if any(not _is_zero(_eval_terms(ts, pre[:i + 1])) for ts in groups.values()):
                    break
                g = {ex[:i] + (ex[i] - 1,) + ex[i + 1:]: c * ex[i] for ex, c in g.items() if ex[i]}
                if not g:
                    raise UnsupportedDomainError("cad: internal error (Lazard residue)")
        den = lcm(*[c.denominator for c in g.values()])
        ints = {ex: int(c * den) for ex, c in g.items()}
        cont = gcd(*ints.values())
        return [(list(ex) + [0] * (self.n - k), str(v // cont)) for ex, v in sorted(ints.items())]

    # ---- driving the lifting
    def nodes_tree(self, m, prune=True):
        """Python nodes of the first m levels (after ``core.build(m)``); a subtree without a true leaf is one node
        whose region is False."""
        rows = {r[0]: r for r in self.core.tree(m, prune)}
        self.sync()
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
        if b.kind == "call" and b.name == "indexedRoot" and val.kind == "call" and val.name == "indexedRoot" and \
                api.degree(val.args[0], b.args[1]) == api.degree(b.args[0], b.args[1]):
            val = _numeric_roots(val)       # the same number of roots: the numbering is unchanged
    except Exception:  # noqa: BLE001
        return b
    return val if api.leaf_count(val) <= api.leaf_count(b) else b


def _numeric_roots(e):
    """indexedRoot(q, v, j) with q free of other symbols (after outer coordinates were substituted) as its exact
    value: the polynomial may have become reducible (b^3 (3125 b^3 - 46656)); roots counted with multiplicity."""
    if e.kind != "call":
        return e
    if e.name == "indexedRoot":
        q, v, j = e.args
        if free_symbols(q) <= {v} and j.is_number():
            co = api.coefficients(expand(q), v)
            d = max(co)
            r = _uni_roots([_fr(co[i]) if i in co else Fraction(0) for i in range(d + 1)])
            flat = [x for x, mult in (r or []) for _ in range(mult)]
            k = int(j.to_python())
            if 1 <= k <= len(flat):
                return _expr_of(flat[k - 1])
    return e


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
    """Run ``make(use_ec)``. An equational constraint that vanishes identically over a cell of positive dimension (a
    curtain) makes the reduced projection incomplete, so the computation is repeated with the full Lazard
    projection, which is complete for every input."""
    try:
        return make(True)
    except UnsupportedDomainError as ex:
        if "not well oriented" not in str(ex) or getattr(_LAST, "ec", None) is None:
            raise
    return make(False)


_LAST = threading.local()


def decompose(formula, vars_, *, equational=True) -> list:
    """The cylindrical algebraic decomposition of R^n adapted to the formula: a list of :class:`Cell` in
    index order, each with its truth value (the formula is constant on every cell)."""
    vs = _vars(vars_)
    n = len(vs)

    def make(ec):
        eng = _Engine(formula, vs, use_ec=equational and ec)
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
    n = len(vs)
    F = _Formula(formula, vs)
    if _trivial(F):
        return _TRUE() if F.tree[1] else _FALSE()

    def make(ec):
        eng = _prepare(F, vs, None, n, use_ec=ec)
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


def _eliminate_linear(formula, prefix):
    """Gaussian elimination of the innermost existential block: exists y (c*y + r == 0 && phi) is phi[y := -r/c]
    when c is a nonzero number and r is free of y (the step of Weispfenning's virtual substitution for a linear
    equation with a constant coefficient; Mathematica's Reduce/Resolve do the same first). Returns the new formula
    and prefix."""
    if not prefix or not prefix[-1][0].lower().startswith("e"):
        return formula, prefix
    if isinstance(formula, (list, tuple)):
        formula = api.and_(*formula)
    elif isinstance(formula, str):
        formula = api.parse(formula)
    block = [v for v in _vars(prefix[-1][1])]
    changed = True
    while changed and block:
        changed = False
        if not (isinstance(formula, Expr) and formula.kind == "call"):
            break
        conj = list(formula.args) if formula.name == "and" else [formula]
        for i, c in enumerate(conj):
            if not (c.kind == "call" and c.name == "eq"):
                continue
            p = expand(c.args[0] - c.args[1])
            for y in block:
                if api.degree(p, y) != 1:
                    continue
                cs = api.coefficients(p, y)
                lead = cs.get(1)
                if lead is None or not lead.is_number() or lead.to_python() == 0:
                    continue
                val = expand(-cs.get(0, number(0)) / lead)
                rest = conj[:i] + conj[i + 1:]
                formula = api.substitute(api.and_(*rest), {y: val}) if rest else _TRUE()
                block = [v for v in block if str(v) != str(y)]
                changed = True
                break
            if changed:
                break
    prefix = list(prefix[:-1]) + ([(prefix[-1][0], block)] if block else [])
    return formula, prefix


# ------------------------------------------------------------------------------------------------ virtual substitution
#
# Quantifier elimination by virtual substitution for blocks in which every atom has degree <= 2 in the eliminated
# variable (V. Weispfenning, "The complexity of linear problems in fields", J. Symbolic Comput. 5, 1988, and
# "Quantifier elimination for real algebra -- the quadratic case and beyond", AAECC 8, 1997; R. Loos and V.
# Weispfenning, "Applying linear quantifier elimination", Comput. J. 36, 1993; the test points and the
# substitution rules as in M. Kosta, "New concepts for real quantifier elimination by virtual substitution", PhD
# thesis, Saarland University, 2016). The answer is simplified as in A. Dolzmann and T. Sturm, "Simplification of
# quantifier-free formulae over ordered fields", J. Symbolic Comput. 24, 1997 (atoms on irreducible factors, sign
# sets of one polynomial merged, context simplification, equations substituted).
#
# Polynomials are dicts {exponent tuple: int} over all the variables (atoms are scaled to integer coefficients); formulas are tuples: ("t",), ("f",),
# ("a", key, mask) with mask a set of signs (bits _VN < 0, _VZ = 0, _VP > 0) of the polynomial QF.polys[key], and
# ("&", children), ("|", children) with sorted children.

_VN, _VZ, _VP = 1, 2, 4
_VMASK = {"<": 1, "<=": 3, "==": 2, "!=": 5, ">": 4, ">=": 6}
_VFLIP = [((m & 1) << 2) | (m & 2) | ((m & 4) >> 2) for m in range(8)]
_VT, _VF = ("t",), ("f",)
_VS_MAX = 150            # formula size above which virtual substitution gives way to the CAD
_VS_WORK = 1000          # atom substitutions above which it gives way
_VS_MAX_ONE = 52         # the same for one quantified variable (where the decomposition is fast)
_VS_LEAVES = 40          # longer answers are replaced by the decomposition (cylindrical, usually shorter then)


class _VSFail(Exception):
    pass


def _padd(p, q):
    r = dict(p)
    for k, v in q.items():
        w = r.get(k, 0) + v
        if w:
            r[k] = w
        else:
            r.pop(k, None)
    return r


def _pneg(p):
    return {k: -v for k, v in p.items()}


def _pmul(p, q):
    if not p or not q:
        return {}
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = tuple([a + b for a, b in zip(k1, k2)])
            w = r.get(k, 0) + v1 * v2
            if w:
                r[k] = w
            else:
                del r[k]
    return r


def _pscale(p, c):
    return {k: v * c for k, v in p.items()} if c else {}


def _pdeg(p, i):
    return max((k[i] for k in p), default=-1)


def _pcoeffs(p, i, d=2):
    """[c_0, ..., c_d] of p in x_i (d >= the degree)."""
    cs = [{} for _ in range(d + 1)]
    for k, v in p.items():
        cs[k[i]][k[:i] + (0,) + k[i + 1:]] = v
    return cs


def _pconst(p):
    if not p:
        return 0
    if len(p) == 1:
        k, v = next(iter(p.items()))
        if not any(k):
            return v
    return None


def _psubst(p, i, r, c):
    """|c|^d p with x_i := r / c (r a polynomial free of x_i, c a nonzero integer, d the degree in x_i): the sign
    of p at the point, with integer coefficients."""
    d = _pdeg(p, i)
    if d <= 0:
        return p
    cs = _pcoeffs(p, i, d)
    out, cp = cs[d], 1
    for j in range(d - 1, -1, -1):
        cp *= c
        out = _padd(_pmul(out, r), _pscale(cs[j], cp))
    return _pneg(out) if c < 0 and d % 2 else out


def _pkey(p):
    return tuple(sorted(p.items()))


class _QF:
    """Quantifier-free formulas over Q[x_1..x_n], simplified on construction."""

    def __init__(self, syms):
        self.syms = syms
        self.n = len(syms)
        self.polys: dict = {}
        self._atoms: dict = {}
        self._univ_cache: dict = {}
        self.work = 0
        self.est = 0
        self.est_max = _VS_MAX

    # ---- atoms
    def _prim(self, p):
        """(primitive p with a positive leading coefficient, sign flipped?)"""
        num, den = 0, 1
        for v in p.values():
            num = gcd(num, v.numerator)
            den = lcm(den, v.denominator)
        flip = p[max(p)] < 0
        if num != 1 or flip:
            num = -num if flip else num
            p = {k: v // num for k, v in p.items()}
        return p, flip

    def _base(self, p, mask):
        k = _pkey(p)
        self.polys.setdefault(k, p)
        return ("a", k, mask)

    def _factors(self, p):
        """[(irreducible primitive factor, exponent)] of a primitive polynomial (cached)."""
        k = _pkey(p)
        r = _VS_FACTORS.get(k)
        if r is None:
            if len(p) == 1:
                (ex, _c), = p.items()
                z = [0] * self.n
                r = []
                for i, e in enumerate(ex):
                    if e:
                        z[i] = 1
                        r.append(({tuple(z): 1}, e))
                        z[i] = 0
            elif all(sum(k) <= 1 for k in p):
                r = [(p, 1)]
            else:
                r = [(self._prim(dict(ts))[0], e) for ts, e in _core.cad_factor(self.n, list(p.items()))]
            if len(_VS_FACTORS) > 20000:
                _VS_FACTORS.clear()
            _VS_FACTORS[k] = r
        return r

    def atom(self, p, mask):
        """The formula sign(p) in mask, on irreducible factors."""
        c = _pconst(p)
        if c is not None:
            s = _VN if c < 0 else _VZ if c == 0 else _VP
            return _VT if mask & s else _VF
        if mask == 0:
            return _VF
        if mask == 7:
            return _VT
        p, flip = self._prim(p)
        if flip:
            mask = _VFLIP[mask]
        key = (_pkey(p), mask)
        r = self._atoms.get(key)
        if r is None:
            r = self._atom_factored(p, mask)
            self._atoms[key] = r
        return r

    def _atom_factored(self, p, mask):
        fs = self._factors(p)
        if len(fs) == 1 and fs[0][1] == 1 and self._psd(fs[0][0]) is None:
            return self._base(p, mask)
        odd, zero = [], []          # odd factors; vanishing conditions of the factors of constant sign
        pos = False                 # a factor that is positive everywhere was dropped
        for f, e in fs:
            z = self._psd(f)
            if z is not None:
                if z is False:
                    pos = True
                else:
                    zero.append(z)
            elif e % 2:
                odd.append(f)
            else:
                zero.append(self._base(f, _VZ))
        if mask == _VZ or mask == _VN | _VP:
            # p = 0 iff some factor vanishes (p != 0 iff none does)
            parts = [self._base(f, mask) for f in odd] + [z if mask == _VZ else self.neg(z) for z in zero]
            return self.or_(parts) if mask == _VZ else self.and_(parts)
        if not zero and not pos:
            q = odd[0]
            for f in odd[1:]:
                q = _pmul(q, f)
            return self._base(q, mask)
        Z = self.or_(zero)
        NZ = self.neg(Z)
        q = None
        for f in odd:
            q = f if q is None else _pmul(q, f)
        parts = []
        if mask & _VZ:
            parts.append(Z if q is None else self.or_([Z, self._base(q, _VZ)]))
        sm = mask & (_VN | _VP)
        if sm:
            parts.append(self.and_([NZ, (_VT if sm & _VP else _VF) if q is None else self._base(q, sm)]))
        return self.or_(parts)

    def _psd(self, f):
        """None unless f has a constant sign: every monomial an even power product with a positive coefficient.
        Then False when f > 0 everywhere (a positive constant term), else the formula f = 0 when every monomial is a
        power of one variable (a^2 + b^4 = 0 iff a = b = 0), else the atom f = 0."""
        if any(v < 0 or any(e % 2 for e in k) for k, v in f.items()):
            return None
        if (0,) * self.n in f:
            return False
        vs = []
        for k in f:
            nz = [i for i, e in enumerate(k) if e]
            if len(nz) != 1:
                return self._base(f, _VZ)
            vs.append(nz[0])
        ex = [0] * self.n
        conds = []
        for i in sorted(set(vs)):
            ex[i] = 1
            conds.append(self._base({tuple(ex): 1}, _VZ))
            ex[i] = 0
        return self.and_(conds)

    # ---- connectives
    def neg(self, f):
        h = f[0]
        if h == "t":
            return _VF
        if h == "f":
            return _VT
        if h == "a":
            return ("a", f[1], 7 & ~f[2])
        return ("|" if h == "&" else "&", tuple(self.neg(g) for g in f[1]))

    def and_(self, xs):
        return self._junct("&", xs)

    def or_(self, xs):
        return self._junct("|", xs)

    def _junct(self, op, xs):
        unit, zero = (_VT, _VF) if op == "&" else (_VF, _VT)
        flat = []
        for x in xs:
            if x == zero:
                return zero
            if x == unit:
                continue
            if x[0] == op:
                flat.extend(x[1])
            else:
                flat.append(x)
        atoms: dict = {}
        rest = set()
        for x in flat:
            if x[0] == "a":
                m = atoms.get(x[1])
                atoms[x[1]] = x[2] if m is None else (m & x[2] if op == "&" else m | x[2])
            else:
                rest.add(x)
        out = []
        for k, m in atoms.items():
            if m == 0 or m == 7:
                if (m == 0) == (op == "&"):
                    return zero
                continue
            out.append(("a", k, m))
        out.extend(rest)
        if not out:
            return unit
        if len(out) == 1:
            return out[0]
        out.sort()
        return (op, tuple(out))

    # ---- substitution of x_i := r in every atom
    def subst_var(self, f, i, r, c):
        """x_i := r / c in every atom."""
        h = f[0]
        if h in ("t", "f"):
            return f
        if h == "a":
            p = self.polys[f[1]]
            if _pdeg(p, i) <= 0:
                return f
            return self.atom(_psubst(p, i, r, c), f[2])
        parts = [self.subst_var(g, i, r, c) for g in f[1]]
        return self.and_(parts) if h == "&" else self.or_(parts)

    # ---- context simplification (Dolzmann-Sturm)
    def simp(self, f, ctx=None):
        """f simplified under ctx (dict key -> sign set known to hold)."""
        h = f[0]
        if h in ("t", "f"):
            return f
        if h == "a":
            if not ctx:
                return f
            m = f[2]
            s = ctx.get(f[1])
            if s is not None:
                m &= s
                if m == s:
                    return _VT
                if m == 0:
                    return _VF
            pt = self._point(f[1])
            if pt is not None:
                # x_i = q excluded by a univariate fact of the context: the atom is about x_i != q
                i, q = pt
                for k2, s2 in ctx.items():
                    u = self._univ(k2)
                    if u is not None and u[0] == i and not (s2 & u[1](q)):
                        if m & (_VN | _VP) == _VN | _VP:
                            return _VT
                        m &= _VN | _VP
                        if m == 0:
                            return _VF
                        break
            return ("a", f[1], m) if m != f[2] else f
        ch = list(f[1])
        for _round in range(3):
            # equations x_i = r (r free of x_i, x_i with a constant coefficient) are substituted into the rest of
            # a conjunction; the negated ones (x_i != r) into the rest of a disjunction
            if h == "&" or h == "|":
                sub = self._eq_subst(ch, _VZ if h == "&" else (_VN | _VP))
                if sub is not None:
                    j, i, r, c = sub
                    rest = [self.subst_var(g, i, r, c) for t, g in enumerate(ch) if t != j]
                    g = self.and_(rest + [ch[j]]) if h == "&" else self.or_(rest + [ch[j]])
                    if g[0] != h:
                        return self.simp(g, ctx)
                    ch = list(g[1])
            new = []
            changed = False
            base = dict(ctx) if ctx else {}
            for o in ch:
                if o[0] == "a":
                    base[o[1]] = base.get(o[1], 7) & (o[2] if h == "&" else 7 & ~o[2])
            for t, g in enumerate(ch):
                if g[0] == "a":
                    # the context of an atom: the siblings (one atom per polynomial) and the outer context
                    c2 = dict(base)
                    o = ctx.get(g[1]) if ctx else None
                    if o is None:
                        del c2[g[1]]
                    else:
                        c2[g[1]] = o
                else:
                    c2 = base
                g2 = self.simp(g, c2)
                changed |= g2 != g
                new.append(g2)
            g = self.and_(new) if h == "&" else self.or_(new)
            if g[0] != h:
                return self.simp(g, ctx) if changed else g
            ch = list(g[1])
            if not changed:
                break
        g = self._absorb(h, ch)
        if g is None and h == "|":
            g = self._merge_guards(ch) or self._resolve(ch)
        if g is not None:
            return self.simp(g, ctx)
        return (h, tuple(ch))

    def _absorb(self, h, ch):
        """A || (A && C) is A (and A && (A || C) is A)."""
        inner = "&" if h == "|" else "|"
        sets = [frozenset(c[1]) if c[0] == inner else frozenset((c,)) for c in ch]
        for j, B in enumerate(sets):
            for t, A in enumerate(sets):
                if t != j and A <= B and (A != B or t < j):
                    out = [c for u, c in enumerate(ch) if u != j]
                    return self.or_(out) if h == "|" else self.and_(out)
        return None

    def _resolve(self, ch):
        """(C && a && D) || (C && !a) is (C && D) || (C && !a) for an atom a (a disjunction of conjunctions)."""
        sets = [frozenset(c[1]) if c[0] == "&" else frozenset((c,)) for c in ch]
        for j, B in enumerate(sets):
            for b in B:
                if b[0] != "a":
                    continue
                na = ("a", b[1], 7 & ~b[2])
                C = B - {b}
                for t, A in enumerate(sets):
                    if t != j and na in A and C <= A and len(A) > 1:
                        out = list(ch)
                        out[t] = self.and_([x for x in A if x != na])
                        return self.or_(out)
        return None

    def _univ(self, k):
        """(i, sign function) when the polynomial involves only x_i."""
        r = self._univ_cache.get(k)
        if r is None:
            p = self.polys[k]
            vs = {i for e in p for i, x in enumerate(e) if x}
            if len(vs) != 1:
                r = False
            else:
                i = vs.pop()
                cs = sorted(((e[i], c) for e, c in p.items()), reverse=True)

                def sign(q, cs=cs):
                    v = sum(c * q ** e for e, c in cs)
                    return _VN if v < 0 else _VZ if v == 0 else _VP
                r = (i, sign)
            self._univ_cache[k] = r
        return r or None

    def _point(self, k):
        """(i, q) when the polynomial is c x_i + c0 with numbers c, c0 (the atom is about x_i versus q = -c0/c)."""
        p = self.polys[k]
        if len(p) > 2:
            return None
        u = self._univ(k)
        if u is None or _pdeg(p, u[0]) != 1:
            return None
        i = u[0]
        cs = _pcoeffs(p, i, 1)
        return i, Fraction(-_pconst(cs[0]), _pconst(cs[1]))

    def _var_of(self, k):
        """(i, c) when the polynomial is c * x_i + r with c a number and r free of x_i (the last such i)."""
        p = self.polys[k]
        for i in range(self.n - 1, -1, -1):
            if _pdeg(p, i) == 1:
                c = _pcoeffs(p, i, 1)[1]
                cc = _pconst(c)
                if cc is not None:
                    return i, cc
        return None

    def _eq_subst(self, ch, mask):
        for j, g in enumerate(ch):
            if g[0] == "a" and g[2] == mask:
                v = self._var_of(g[1])
                if v is None:
                    continue
                i, c = v
                p = self.polys[g[1]]
                if not any(o is not g and self._mentions(o, i) for o in ch):
                    continue
                return j, i, _pneg(_pcoeffs(p, i, 1)[0]), c
        return None

    def _mentions(self, f, i):
        h = f[0]
        if h == "a":
            return _pdeg(self.polys[f[1]], i) > 0
        if h in ("&", "|"):
            return any(self._mentions(g, i) for g in f[1])
        return False

    def _merge_guards(self, ch):
        """(x_i != r && P) || (x_i == r && Q) with Q = P[x_i := r] is P (also P || (x_i == r && Q))."""
        for j, z in enumerate(ch):
            conj = z[1] if z[0] == "&" else (z,)
            for e in conj:
                if e[0] != "a" or e[2] != _VZ:
                    continue
                v = self._var_of(e[1])
                if v is None:
                    continue
                i, c = v
                r = _pneg(_pcoeffs(self.polys[e[1]], i, 1)[0])
                Q = self.and_([x for x in conj if x is not e])
                for t, o in enumerate(ch):
                    if t == j:
                        continue
                    oc = o[1] if o[0] == "&" else (o,)
                    P = self.and_([x for x in oc if not (x[0] == "a" and x[1] == e[1] and x[2] == (_VN | _VP))])
                    if self.simp(self.subst_var(P, i, r, c)) == Q:
                        out = [x for u, x in enumerate(ch) if u != j and u != t] + [P]
                        return self.or_(out)
        return None


_VS_FACTORS: dict = {}


def _vs_ints(p):
    """A positive multiple of p with integer coefficients."""
    den = 1
    for v in p.values():
        den = lcm(den, v.denominator)
    return {k: int(v * den) for k, v in p.items()}


def _vs_size(f):
    return sum(_vs_size(g) for g in f[1]) if f[0] in ("&", "|") else 1


def _vs_sign(Q, A, B, D, mask):
    """sign(A + B sqrt(D)) in mask, for D >= 0."""
    if not B:
        return Q.atom(A, mask)
    R = _padd(_pmul(A, A), _pneg(_pmul(_pmul(B, B), D)))            # A^2 - B^2 D
    parts = []
    if mask & _VN:
        parts.append(Q.or_([Q.and_([Q.atom(A, _VN), Q.atom(R, _VP)]),
                            Q.and_([Q.atom(B, _VN | _VZ), Q.or_([Q.atom(A, _VN), Q.atom(R, _VN)])])]))
    if mask & _VZ:
        parts.append(Q.and_([Q.atom(_pmul(A, B), _VN | _VZ), Q.atom(R, _VZ)]))
    if mask & _VP:
        parts.append(Q.or_([Q.and_([Q.atom(A, _VP), Q.atom(R, _VP)]),
                            Q.and_([Q.atom(B, _VP | _VZ), Q.or_([Q.atom(A, _VP), Q.atom(R, _VN)])])]))
    return Q.or_(parts)


def _vs_at(Q, cs, T, mask):
    """(c2 x^2 + c1 x + c0)[x := (p + q sqrt(D)) / d] in mask (d != 0): the sign of d^2 times the value."""
    al, be, ga = cs
    p0, q, D, d = T
    A = _padd(_padd(_pmul(al, _padd(_pmul(p0, p0), _pmul(_pmul(q, q), D))), _pmul(_pmul(be, d), p0)),
              _pmul(ga, _pmul(d, d)))
    B = _padd(_pscale(_pmul(_pmul(al, p0), q), 2), _pmul(_pmul(be, d), q))
    return _vs_sign(Q, A, B, D, mask)


def _vs_atom(Q, p, i, mask, T, eps):
    """The atom sign(p) in mask with x_i := T (+ eps); T = None is -oo."""
    Q.work += 1
    if Q.work > _VS_WORK:
        raise _VSFail
    cs = _pcoeffs(p, i)
    al, be, ga = cs[2], cs[1], cs[0]
    zero = Q.and_([Q.atom(al, _VZ), Q.atom(be, _VZ), Q.atom(ga, _VZ)])
    parts = []
    if T is None:
        # at -oo: the sign of the leading term
        for s, o in ((_VN, _VP), (_VP, _VN)):
            if mask & s:
                parts.append(Q.or_([Q.atom(al, s), Q.and_([Q.atom(al, _VZ), Q.or_([
                    Q.atom(be, o), Q.and_([Q.atom(be, _VZ), Q.atom(ga, s)])])])]))
        if mask & _VZ:
            parts.append(zero)
        return Q.or_(parts)
    cs = (al, be, ga)
    if not eps:
        return _vs_at(Q, cs, T, mask)
    # T + eps: the sign of the first derivative that does not vanish at T
    d1 = ({}, _pscale(al, 2), be)
    for s in (_VN, _VP):
        if mask & s:
            parts.append(Q.or_([_vs_at(Q, cs, T, s), Q.and_([
                _vs_at(Q, cs, T, _VZ), Q.or_([_vs_at(Q, d1, T, s), Q.and_([_vs_at(Q, d1, T, _VZ), Q.atom(al, s)])])])]))
    if mask & _VZ:
        parts.append(zero)
    return Q.or_(parts)


def _vs_subst(Q, f, i, T, eps):
    h = f[0]
    if h in ("t", "f"):
        return f
    if h == "a":
        p = Q.polys[f[1]]
        if _pdeg(p, i) <= 0:
            return f
        return _vs_atom(Q, p, i, f[2], T, eps)
    parts = [_vs_subst(Q, g, i, T, eps) for g in f[1]]
    return Q.and_(parts) if h == "&" else Q.or_(parts)


def _vs_atoms(Q, f, i, out):
    h = f[0]
    if h == "a":
        if _pdeg(Q.polys[f[1]], i) > 0:
            out.append(f)
    elif h in ("&", "|"):
        for g in f[1]:
            _vs_atoms(Q, g, i, out)
    return out


def _vs_points(Q, p, i, eps, out, seen):
    """The test points from the roots of p in x_i: (guard, (p0, q, D, d), eps)."""
    cs = _pcoeffs(p, i)
    a, b, c = cs[2], cs[1], cs[0]
    z = (0,) * Q.n
    if a:
        D = _padd(_pmul(b, b), _pscale(_pmul(a, c), -4))
        g = Q.and_([Q.atom(a, _VN | _VP), Q.atom(D, _VZ | _VP)])
        dc = _pconst(D)
        signs = (1,) if dc == 0 else (1, -1)
        for s in signs:
            T = (_pneg(b), {z: s} if dc != 0 else {}, D if dc != 0 else {}, _pscale(a, 2))
            key = (_pkey(T[0]), s, _pkey(T[2]), _pkey(T[3]), eps)
            if key not in seen and g != _VF:
                seen.add(key)
                out.append((g, T, eps))
        if _pconst(a) is not None:
            return
        g = Q.and_([Q.atom(a, _VZ), Q.atom(b, _VN | _VP)])
    else:
        g = Q.atom(b, _VN | _VP)
    T = (_pneg(c), {}, {}, b)
    key = (_pkey(T[0]), 0, (), _pkey(b), eps)
    if key not in seen and g != _VF:
        seen.add(key)
        out.append((g, T, eps))


def _vs_exists(Q, f, i):
    """exists x_i f, quantifier free (_VSFail when an atom has degree > 2 in x_i)."""
    h = f[0]
    if h == "|":
        return Q.or_([_vs_exists(Q, g, i) for g in f[1]])
    if h == "&":
        free = [g for g in f[1] if not Q._mentions(g, i)]
        if free:
            dep = [g for g in f[1] if Q._mentions(g, i)]
            return Q.and_(free + [_vs_exists(Q, Q.and_(dep), i)])
    elif not Q._mentions(f, i):
        return f
    ats = _vs_atoms(Q, f, i, [])
    for a in ats:
        if _pdeg(Q.polys[a[1]], i) > 2:
            raise _VSFail
    conj = f[1] if h == "&" else (f,)
    # Gauss: an equation among the conjuncts gives the only test points (its roots), plus the case where it
    # vanishes identically in x_i
    best = None
    for g in conj:
        if g[0] == "a" and g[2] == _VZ:
            p = Q.polys[g[1]]
            d = _pdeg(p, i)
            if d > 0:
                cs = _pcoeffs(p, i)
                score = (d, _pconst(cs[d]) is None, len(p))
                if best is None or score < best[0]:
                    best = (score, g, p)
    pts: list = []
    seen: set = set()
    out = []
    if best is not None:
        _s, g, p = best
        _vs_points(Q, p, i, False, pts, seen)
        allz = Q.and_([Q.atom(c, _VZ) for c in _pcoeffs(p, i)])
        if allz != _VF:
            out.append(_vs_exists(Q, Q.and_([x for x in conj if x is not g] + [allz]), i))
    else:
        out.append(_vs_subst(Q, f, i, None, False))
        for a in ats:
            if a[2] != 7:
                _vs_points(Q, Q.polys[a[1]], i, not (a[2] & _VZ), pts, seen)
    size = sum(_vs_size(o) for o in out)
    # the substitutions below, over the whole elimination (a square root multiplies the atoms up to eightfold)
    Q.est += sum(8 if T[1] else 1 for _g, T, _e in pts) * _vs_size(f)
    if Q.est > Q.est_max:
        raise _VSFail
    for g, T, eps in pts:
        out.append(Q.and_([g, _vs_subst(Q, f, i, T, eps)]))
        size += _vs_size(out[-1])
        if size > _VS_MAX:
            raise _VSFail
    return Q.or_(out)


def _vs_expr(Q, f):
    h = f[0]
    if h == "t":
        return _TRUE()
    if h == "f":
        return _FALSE()
    if h == "a":
        p = Q.polys[f[1]]
        c0 = p.get((0,) * Q.n, 0)
        e = number(0)
        for k, v in sorted(p.items(), reverse=True):
            if not any(k):
                continue
            t = number(v)
            for s, x in zip(Q.syms, k):
                if x:
                    t = t * s ** x
            e = e + t
        rhs = number(-c0)
        m = f[2]
        if m == _VN:
            return api.lt(e, rhs)
        if m == _VN | _VZ:
            return api.le(e, rhs)
        if m == _VZ:
            return api.eq(e, rhs)
        if m == _VN | _VP:
            return api.ne(e, rhs)
        if m == _VP:
            return api.gt(e, rhs)
        return api.ge(e, rhs)
    parts = [_vs_expr(Q, g) for g in f[1]]
    return api.and_(*parts) if h == "&" else api.or_(*parts)


def _vs_wanted(F, allv, m):
    """An equation in which a monomial of the quantified variables has a coefficient with free variables
    (a x + b y = 1)."""
    qv, fv = allv[m:], set(map(str, allv[:m]))
    eqs = []

    def walk(t):
        if t[0] == "atom":
            if t[2] == "==":
                eqs.append(t)
        elif t[0] in ("and", "or"):
            for u in t[1]:
                walk(u)
    walk(F.tree)
    for t in eqs:
        p = F.polys[t[1]]
        if p.is_number():
            continue
        for k, c in api.coefficients(p, qv).items():
            if any(k) and not c.is_number() and {str(v) for v in free_symbols(c)} & fv:
                return True
    return False


def _vs_qe(F, allv, m, quant, small=False):
    """Quantifier elimination by virtual substitution, or None when some atom has degree > 2 in the variable to
    eliminate (or the formula grows too large): every block from the innermost one, a universal block as
    not exists not."""
    for p in F.polys:
        if not p.is_number():
            for v in allv[m:]:
                if api.degree(p, v) > 2:
                    return None
    Q = _QF(allv)
    if small:
        Q.est_max = _VS_MAX_ONE
    polys = []
    for p in F.polys:
        if p.is_number():
            polys.append(_vs_ints({(0,) * Q.n: _fr(p)} if _fr(p) else {}))
        else:
            polys.append(_vs_ints({tuple(k): _fr(c) for k, c in api.coefficients(p, allv).items()}))

    def walk(t):
        if t[0] == "const":
            return _VT if t[1] else _VF
        if t[0] == "atom":
            return Q.atom(polys[t[1]], _VMASK[t[2]])
        ps = [walk(u) for u in t[1]]
        return Q.and_(ps) if t[0] == "and" else Q.or_(ps)
    f = Q.simp(walk(F.tree))
    try:
        for i in range(len(allv) - 1, m - 1, -1):
            if quant[i - m] == "E":
                f = _vs_exists(Q, f, i)
            else:
                f = Q.neg(_vs_exists(Q, Q.neg(f), i))
            f = Q.simp(f)
            if _vs_size(f) > _VS_MAX:
                return None
    except _VSFail:
        return None
    return _vs_expr(Q, f)


def _closed_truth(F):
    """The truth of a formula without variables (every atom polynomial is a number)."""
    def walk(t):
        if t[0] == "const":
            return t[1]
        if t[0] == "atom":
            p = F.polys[t[1]]
            try:
                return _TEST[t[2]](_fr(p))
            except TypeError:           # an algebraic number (radicals, root objects)
                from .algebraic import to_algnum
                return _TEST[t[2]](to_algnum(p).sign())
        vals = [walk(u) for u in t[1]]
        return all(vals) if t[0] == "and" else any(vals)
    return walk(F.tree)


def _reduce(formula, vars_, prefix, free):
    formula, prefix = _eliminate_linear(formula, prefix)
    fv = _vars(vars_) if vars_ is not None and not (isinstance(vars_, (list, tuple)) and not vars_) else []
    quant = []
    qv = []
    for q, vs in prefix:
        for v in _vars(vs):
            qv.append(v)
            quant.append("E" if q.lower().startswith("e") else "A")
    allv = fv + qv
    if not allv:
        if formula is not None and not isinstance(formula, (str, list, tuple, bool)) and not free_symbols(formula):
            return _TRUE() if _closed_truth(_Formula(formula, [])) else _FALSE()   # all eliminated above
        raise UsageError("cad: no variables")
    F = _Formula(formula, allv)
    if _trivial(F):
        return _TRUE() if F.tree[1] else _FALSE()
    m = len(fv)
    quants = [None] * m + quant
    if m > 0 and len(quant) == 2 and len(allv) >= 4 and all(q == "E" for q in quant) and _vs_wanted(F, allv, m):
        # an existential block of two variables in which every atom has degree <= 2 and an equation has a
        # parametric coefficient (the projection over the free variables is then large): virtual substitution,
        # then the decomposition of the (small) quantifier-free answer in the free variables when that is shorter.
        # Elsewhere the decomposition is as fast or faster (measured on the corpus).
        r = _vs_qe(F, allv, m, quant)
        if r is not None:
            if api.leaf_count(r) <= _VS_LEAVES:
                return r
            c = _reduce(r, fv, [], None)
            return c if api.leaf_count(c) < api.leaf_count(r) else r
    if m >= 2 and quant == ["E"]:
        # one existential variable of degree <= 2: the virtual-substitution answer when it is short (it is not
        # cylindrical; Mathematica's Resolve answers in this form), else the decomposition
        r = _vs_qe(F, allv, m, quant, small=True)
        if r is not None and api.leaf_count(r) <= _VS_LEAVES:
            return r
    if m == 0:
        # a closed formula: the cylindrical algebraic covering decides it without a full decomposition
        r = _cover(F, allv, quant)
        if r is not None:
            return _TRUE() if r[0] else _FALSE()

    def make(ec):
        eng = _prepare(F, allv, quants, m, use_ec=ec)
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
    if want == 1:
        r = _cover(F, vs, ["E"] * len(vs), witness=True)
        if r is not None:
            return [{v: _expr_of(x) for v, x in zip(vs, r[1])}] if r[0] else []

    def make(ec):
        eng = _prepare(F, vs, None, len(vs), use_ec=ec)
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
