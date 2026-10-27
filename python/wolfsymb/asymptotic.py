"""Asymptotic expansions (core plan, track C6b): Mathematica's ``Asymptotic`` and ``AsymptoticSolve``.

``asymptotic(f, x, x0, n)`` returns the first ``n`` terms of the expansion of ``f`` as x -> x0 (x0 = oo, -oo or a
finite point approached from above) in the scale of powers, logarithms and exponentials:

1. power-log expansions (also with symbolic coefficients) come from the series engine;
2. otherwise, and for nested exponentials/logarithms (exp(x + exp(-x)), log(log x) / x, ...), the terms are
   computed one at a time by Gruntz's algorithm (``gruntz._leadterm``: MRV set, rewriting in w = exp(-A),
   recursion on the coefficient), subtracting each term before taking the next.

``asymptotic_solve(F, y, x, n)`` expands the algebraic branches y(x) of F(x, y) = 0 as x -> oo by the Newton
polygon / Puiseux method (Walker 1950 "Algebraic Curves"; Bruno 2000 "Asymptotic behaviour and expansions of
solutions of an ordinary differential equation"; the dominant balance is read off the lower convex hull of the
exponent set, each edge polynomial is solved exactly, and the branch is continued by substituting the
leading terms): branches y = c x^a (1 + ...) with rational a and algebraic c.
"""
from __future__ import annotations

from fractions import Fraction

from . import api as _api
from .errors import UnsupportedDomainError
from .gruntz import gruntz_asymptotic

ASYMPTOTIC_CREDITS = [
    "Gruntz: On computing limits in a symbolic manipulation system (PhD thesis, ETH Zurich, 1996)",
    "Salvy and Shackell: Symbolic asymptotics: multiseries of inverse functions (J. Symbolic Comput. 27, 1999)",
    "Walker: Algebraic Curves (Princeton 1950): Newton polygon and Puiseux expansions",
    "Bruno: Asymptotic behaviour and expansions of solutions of an ordinary differential equation (Russian Math. Surveys 59, 2004)",
]


def _sum(terms):
    out = _api.number(0)
    for t in terms:
        out = out + t
    return out


def asymptotic(f, x, x0=None, n=1, *, terms=None, point=None, budget=None):
    """The first ``n`` terms of the asymptotic expansion of f as x -> x0 (default oo). ``terms`` and ``point`` are
    the keyword names of ``api.asymptotic``; ``budget`` is accepted for compatibility."""
    if terms is not None:
        n = terms
    if point is not None:
        x0 = point
    x0 = _api.oo if x0 is None else x0
    f = _api._as_expr(f, x.context)
    if not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    # 1. power-log scale through the series engine
    try:
        r = _api.asymptotic(f, x, x0, n) if x0 is _api.oo or x0 is _api._minus_oo else None
        if x0 is not _api.oo and x0 is not _api._minus_oo:
            r = _api.series(f, x, x0, terms=n).truncate()
        if r is not None and not (r == 0) and not (r == f):
            return r
    except Exception:
        pass
    # 2. Gruntz leading terms
    t = _api.symbol("wsAsT", x.context)
    if x0 is _api.oo:
        g, back = f, None
    elif x0 is _api._minus_oo:
        g, back = _api.substitute(f, {x: -x}), {x: -x}
    else:
        x0e = _api._as_expr(x0, x.context)
        g, back = _api.substitute(f, {x: x0e + 1 / x}), {x: 1 / (x - x0e)}
    terms = gruntz_asymptotic(g, x, n)
    if not terms:
        raise UnsupportedDomainError("asymptotic expansion not found in the exp-log scale")
    out = _sum(terms)
    if back:
        out = _api.substitute(out, back)
    return out


def _is_rational_number(c):
    return c.kind == "number" and c.is_number() and _api._core.free_symbols(c) == set()


def _clean(c):
    """Exact normal form of a coefficient in Q(radicals)."""
    from .calculus import is_zero
    if c.kind == "number":
        return c
    c = _api.expand(c)
    if c == 0 or is_zero(c, True):
        return _api.number(0)
    try:
        return _api.simplify(c)
    except Exception:
        return c


def _terms_of(F, y, x):
    d = _api.coefficients(_api.expand(F), [x, y])
    out = {}
    for (i, j), c in d.items():
        out[(Fraction(i), int(j))] = c
    return out


def _hull_edges(terms):
    """[(a, edge points)] for the exponents a of the dominant balances i + a j (a real slope) between at least two
    different powers of y; the maximum of i + a*j over all terms is attained on the edge."""
    pts = list(terms)
    cands = {}
    for p in pts:
        for q in pts:
            if p[1] < q[1]:
                a = (p[0] - q[0]) / (q[1] - p[1])
                m = p[0] + a * p[1]
                if all(r[0] + a * r[1] <= m for r in pts):
                    cands.setdefault(a, [r for r in pts if r[0] + a * r[1] == m])
    return sorted(cands.items(), key=lambda t: -t[0])


def _edge_roots(edge, terms):
    """Nonzero roots (value, multiplicity) of the edge polynomial sum c_ij z^j."""
    from .algebraic import roots
    z = _api.symbol("wsAsZ")
    js = sorted({j for _, j in edge})
    j0 = js[0]
    P = _api.number(0)
    for (i, j) in edge:
        P = P + terms[(i, j)] * z ** (j - j0)
    if all(c.kind == "number" for c in (terms[e] for e in edge)):
        return roots(P, z)
    if max(js) - j0 == 1:
        b = terms[next(e for e in edge if e[1] == j0)]
        a = terms[next(e for e in edge if e[1] == j0 + 1)]
        return [(_clean(-b / a), 1)]
    return None


def _substitute_branch(terms, c, a):
    """terms of F(x, c x^a + u) in u."""
    from math import comb
    out = {}
    for (i, j), co in terms.items():
        for k in range(j + 1):
            key = (i + a * (j - k), k)
            out[key] = out.get(key, _api.number(0)) + co * comb(j, k) * c ** (j - k)
    res = {}
    for k, v in out.items():
        v = _clean(v)
        if not (v == 0):
            res[k] = v
    return res


def _branches(terms, amax, depth):
    out = []
    if not terms or len({j for _, j in terms}) < 2:
        return out
    for a, edge in _hull_edges(terms):
        if amax is not None and not a < amax:
            continue
        rts = _edge_roots(edge, terms)
        if rts is None:
            continue
        for c, mult in rts:
            if c == 0:
                continue
            sub = [(c, a)]
            if depth > 1:
                nt = _substitute_branch(terms, c, a)
                if nt and (Fraction(0), 0) not in {(k[0] * 0, k[1]) for k in nt if k[1] == 0}:
                    pass
                deeper = _branches(nt, a, depth - 1) if any(k[1] == 0 for k in nt) else []
                if deeper:
                    out.extend([sub + d for d in deeper])
                    continue
            out.append(sub)
    return out


def asymptotic_solve(F, y, x, n=1):
    """Asymptotic branches y(x) of the algebraic equation F(x, y) = 0 (a polynomial, or lhs - rhs of an equation) as
    x -> +oo, each with up to ``n`` terms c x^a (exponents a decreasing). Returns a list of expressions."""
    F = _api._as_expr(F, x.context)
    terms = _terms_of(F, y, x)
    res = []
    for br in _branches(terms, None, n):
        e = _api.number(0)
        for c, a in br:
            e = e + c * x ** _api.rational(a.numerator, a.denominator)
        res.append(e)
    return res
