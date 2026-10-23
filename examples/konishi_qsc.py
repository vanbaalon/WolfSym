"""Konishi anomalous dimension from the Quantum Spectral Curve at weak coupling.

A port of the perturbative pipeline of N. Gromov's prototype notebook
``2025 Norm/Kolya/WeakCoupling4.nb`` (cells 109-168, built on ``QSCWeakCoupling2.m``)
to WolfSymb's eta-module. The state is the sl(2) Konishi operator, twist L = J1 = 2
and spin S = 2; the coupling g = sqrt(lambda)/(4 pi).

Unknowns
    P_a(u) is the ansatz ``PSdn`` in the Zhukovsky variable x(u), with coefficients
    cd[a, n] = g^(...) sum_m g^(2m) cd(a, n, m) (``slan``), Delta = 4 + 12 g^2 +
    sum_{n>=2} delta(n) g^(2n) (``sld``), zero modes bb(ord, i, j) of each iteration
    step and the gluing constant alpha(g) = g^2 sum_i alpha(i) g^(2i).

One loop order ``ord`` (= 2, 4, ...) is three steps, as in the notebook:

    iterate(ord)       Q_{a|i}(u + i/2) - Q_{a|i}(u - i/2) = -P_a P^b Q_{b|i}(u - i/2) is
                       solved for the next correction, Q = Q0 (1 + Sigma[Q0(u+i)^-1 dS])
                       (``Iterate``): EtaAlgebra products (quasi-shuffle), shifts and
                       Sigma, plus constant zero modes bb.
    purify(ord)        Q_i = -P^a Q_{a|i} must behave as B_i u^(Mhat_i - 1) at large u:
                       no growing terms, no odd powers, no log u (``Purification``).
                       EtaAlgebra.large_u gives the expansions, solve_linear the bb and
                       delta.
    glue(ord)          Q~_i = -P~^a Q_{a|i}(u + i/2) (P~: x -> 1/x) is matched with
                       alpha Q_3(-u), -alpha Q_4(-u), Q_1(-u)/alpha, -Q_2(-u)/alpha in the
                       Laurent expansion at u = 0 up to u^6 (``GluingAll``):
                       EtaAlgebra.small_u (multiple zeta values reduced by zeta_reduce)
                       and a sequential linear solve.

After ``ord`` the coefficient of g^(ord + 2) in Delta is fixed:

    Delta = 4 + 12 g^2 - 48 g^4 + 336 g^6 + (576 z3 - 1440 z5 - 2496) g^8
            - 96 (54 z3^2 - 72 z3 + 90 z5 - 315 z7 - 158) g^10 + ...

Truncated power series in g are Python dicts {power: expression} (class ``GS``); every
coefficient is free of g and is kept in EtaAlgebra canonical form.

Run ``python examples/konishi_qsc.py 6`` for Delta through g^8 (default: order 2).
"""

from __future__ import annotations

import sys
import time
from fractions import Fraction

import wolfsymb as ws
from wolfsymb.eta import EtaAlgebra

u = ws.symbol("u")
LU = ws.symbol("logu")          # stands for log(u) in large-u expansions
I = ws.I
ZERO = ws.number(0)
E = EtaAlgebra(u)                # convention "QSCWeakCoupling": Sigma inverts F(u + I) - F(u)

CHI = [[0, 0, 0, -1], [0, 0, 1, 0], [0, -1, 0, 0], [1, 0, 0, 0]]   # chi^{ab} (``\[Chi]up``)
CUTP = 12                        # terms in the x-expansion of P (``cutP``)
CUTCD = 14                       # orders in g of each P coefficient (``cutcd``)
UPW = 6                          # gluing: Laurent expansion at u = 0 up to u^UPW (``pwu``)
LARGE_U_ORDER = 14               # purification: ratio expanded to u^-14


def _e(x):
    return x if isinstance(x, ws.Expr) else ws.number(x)


# ----------------------------------------------------------------- unknowns

_KNOWN_CD = {(2, 1, 0): -18, (3, 1, 0): 1, (4, 1, 0): Fraction(1, 2), (4, 2, 0): 2, (4, 3, 0): Fraction(1, 2)}


def cd(a, n, m):
    """Coefficient cd[a, n, m] of the P ansatz (five are fixed at leading order, cell 121)."""
    if (a, n, m) in _KNOWN_CD:
        return ws.number(_KNOWN_CD[(a, n, m)])
    return ws.symbol(f"cd{a}n{n}m{m}")


def delta(n):
    return ws.symbol(f"delta{n}")


def bb(o, i, j):
    return ws.symbol(f"bb{o}i{i}j{j}")


def alpha(i):
    return ws.symbol(f"alpha{i}")


def is_unknown(s) -> bool:
    return s.is_symbol and s.name.startswith(("cd", "delta", "bb", "alpha"))


# ----------------------------------------------------------------- truncated series in g

class GS:
    """A truncated Laurent series in g: {power: coefficient}, coefficients free of g."""

    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = {k: v for k, v in (c or {}).items() if v != 0}

    @staticmethod
    def const(x, k=0):
        return GS({k: _e(x)})

    def __getitem__(self, k):
        return self.c.get(k, ZERO)

    def __add__(self, o):
        if not isinstance(o, GS):
            o = GS.const(o)
        keys = set(self.c) | set(o.c)
        return GS({k: E.canonical(self[k] + o[k]) for k in keys})

    def __neg__(self):
        return GS({k: -v for k, v in self.c.items()})

    def __sub__(self, o):
        return self + (-o)

    def scale(self, x):
        return GS({k: E.canonical(v * x) for k, v in self.c.items()})

    def shift(self, k):
        """Multiply by g^k."""
        return GS({p + k: v for p, v in self.c.items()})

    def trunc(self, top):
        return GS({k: v for k, v in self.c.items() if k <= top})

    def map(self, f):
        return GS({k: f(v) for k, v in self.c.items()})

    def valuation(self):
        return min(self.c) if self.c else None

    def mul(self, o, top, simplify=E.canonical):
        acc = {}
        for i, a in self.c.items():
            for j, b in o.c.items():
                if i + j <= top:
                    acc.setdefault(i + j, []).append(a * b)
        return GS({k: simplify(ws.add(*v)) for k, v in acc.items()})

    def inverse(self, top):
        """1/self through g^top (the leading coefficient must be invertible)."""
        v = self.valuation()
        a = {k - v: c for k, c in self.c.items()}
        inv0 = E.canonical(1 / a[0])
        b = [inv0]
        for n in range(1, top + v + 1):
            s = ws.add(*[a.get(k, ZERO) * b[n - k] for k in range(1, n + 1)])
            b.append(E.canonical(-inv0 * s))
        return GS({n - v: c for n, c in enumerate(b)})

    def subs(self, sol):
        if not sol:
            return self
        return GS({k: E.canonical(ws.substitute(v, sol)) for k, v in self.c.items()})

    def free_symbols(self):
        out = set()
        for v in self.c.values():
            out |= ws.free_symbols(v)
        return out


def gsum(items, simplify=E.canonical):
    items = list(items)
    keys = set().union(*[x.c.keys() for x in items]) if items else set()
    return GS({k: simplify(ws.add(*[x[k] for x in items])) for k in keys})


def gexp(x, top):
    """exp(x) for a series x without constant term."""
    out, term = GS.const(1), GS.const(1)
    for n in range(1, top // max(1, x.valuation()) + 1):
        term = term.mul(x, top).scale(ws.rational(1, n))
        out = out + term
    return out


# ----------------------------------------------------------------- charges and P functions

def delta_series(top):
    """Delta = 4 + 12 g^2 + sum_{n>=2} delta(n) g^(2n) (``sld``; 12 is the one-loop input)."""
    d = {0: ws.number(4), 2: ws.number(12)}
    for n in range(2, CUTCD + 1):
        if 2 * n <= top:
            d[2 * n] = delta(n)
    return GS(d)


def _mhat(D):
    """Mhat_i for S = 2, N = 0: {Delta/2, Delta/2 + 1, -Delta/2, 1 - Delta/2}."""
    h = D.scale(ws.rational(1, 2))
    return [h, h + 1, -h, -h + 1]


MT = [2, 1, 0, -1]               # Mt_a for J1 = 2, J2 = J3 = 0


def ad_coefficients(top):
    """A_1 = -AAs_1, A_2 = AAs_2, A_3 = A_4 = 1 (notebook cells 18-19), AAs_a = i prod_j (Mt_a - Mh_j)
    / prod_{b != a} (Mt_a - Mt_b), as series in g."""
    mh = _mhat(delta_series(top + 2))
    out = []
    for a0 in (0, 1):
        num = GS.const(I)
        for j in range(4):
            num = num.mul(-mh[j] + MT[a0], top + 2)
        den = 1
        for b in range(4):
            if b != a0:
                den *= MT[a0] - MT[b]
        out.append(num.scale(ws.rational(1, den)).trunc(top + 2))
    return [-out[0], out[1], GS.const(1), GS.const(1)]


def bbs_coefficients(top):
    """BBs_i = i prod_j (Mh_i - Mt_j) / prod_{k != i} (Mh_i - Mh_k) (QSCWeakCoupling2.m, L = S = 2)."""
    mh = _mhat(delta_series(top + 2))
    out = []
    for a0 in range(4):
        num = GS.const(I)
        for j in range(4):
            num = num.mul(mh[a0] - MT[j], top + 2)
        den = GS.const(1)
        for b in range(4):
            if b != a0:
                den = den.mul(mh[a0] - mh[b], top + 2)
        out.append(num.mul(den.inverse(top + 2), top))
    return out


def _catalan(k):
    from math import comb
    return comb(2 * k, k) // (k + 1)


class _Zhukovsky:
    """1/x and x through s/g = 1/x = g Ys and t/g = x = Yt/g, where s = g/x = sum_k C_k g^(2k+2)
    u^-(2k+1) (Catalan numbers C_k) and t = g x = u - s; Ys, Yt are series in g^2 known
    to relative order ``rel``."""

    def __init__(self, rel):
        self.rel = rel
        ys = GS({2 * k: ws.number(_catalan(k)) * u ** (-(2 * k + 1)) for k in range(rel // 2 + 1)})
        self.base = {"s": ys, "t": GS({0: u}) - ys.shift(2)}
        self.sign = {"s": 1, "t": -1}
        self._rel = {}

    def power(self, which, m):
        """(1/x)^m (which="s") or x^m (which="t") as a series in g."""
        return self._relpow(which, m).shift(self.sign[which] * m)

    def _relpow(self, which, m):
        key = (which, m)
        if key not in self._rel:
            self._rel[key] = GS.const(1) if m == 0 else self._relpow(which, m - 1).mul(self.base[which], self.rel)
        return self._rel[key]


def _cd_series(a, n):
    """cd[a, n] in terms of the cd(a, n, m) (``slan`` at omega = 0), as {power: coefficient}."""
    if a == 1:
        lead = 2 * n - 1 + 4
    elif a == 2:
        lead = 2 if n == 1 else 2 * n - 2 + 4
    elif a == 3:
        lead = 1 + 2 if n == 1 else 2 * n - 1 + 4
    else:
        lead = 2 * n - 2 if n <= 3 else 2 * n
    return lead, GS({lead + 2 * m: cd(a, n, m) for m in range(CUTCD + 1)})


def p_functions(top, tilde=False):
    """P_a(u) (or P~_a(u), x -> 1/x) for J1 = 2 through g^top: (g x)^-1 PSdn_a (notebook cells 28, 124, 129)."""
    work = top + 6                     # the prefactor (g x)^-1 starts at g^-2 at worst
    Z = _Zhukovsky(work + 6)
    y, z = ("t", "s") if tilde else ("s", "t")   # x^-m -> Z.power(y, m); x^m -> Z.power(z, m)
    Y = lambda m: Z.power(y, m)
    W = lambda m: Z.power(z, m)
    A = ad_coefficients(work)

    def cdsum(a, power, factor=1):
        terms = []
        for n in range(1, CUTP + 1):
            lead, c = _cd_series(a, n)
            m = power(n)
            if lead + Z.sign[y] * m > work:
                continue
            terms.append(c.mul(Y(m), work).scale(_e(factor)))
        return gsum(terms)

    psdn = [
        A[0].mul(Y(1), work).shift(-1) + cdsum(1, lambda n: 2 * n + 1, I),   # A1/(g x) + i sum cd1n/x^(2n+1)
        A[1] + cdsum(2, lambda n: 2 * n, I),                                # A2 + i sum cd2n/x^(2n)
        A[2].mul(W(1), work).shift(1) + cdsum(3, lambda n: 2 * n + 1),      # A3 g x + sum cd3n/x^(2n+1)
        A[3].mul(W(2), work).shift(2) + cdsum(4, lambda n: 2 * n - 2),      # A4 (g x)^2 + sum cd4n/x^(2n-2)
    ]
    pref = Y(1).shift(-1)                                                   # (g x)^(-J1/2) = 1/(g x)
    return [pref.mul(p, top) for p in psdn]


# ----------------------------------------------------------------- leading order

def qdn0():
    """Q_{a|i}(u - i/2) at leading order with columns rescaled by {1/g^2, 1, 1, g^2} (cells 135-136).

    The notebook writes it with PolyGamma[1, 1/2 - i u] -> -eta(u + i/2, 2) (``slpsi1``) and
    eta(u + i/2, 3); after u -> u - i/2 only eta(u, 2) and eta(u, 3) remain."""
    v = u - I / 2
    h2, h3 = -ws.eta(u, 2), ws.eta(u, 3)          # h2 = PolyGamma[1, -i u]
    rows = [   # rows i = 1..4 of the transposed table, each a list over a = 1..4: (power of g, coefficient)
        [{0: -6 * I}, {0: -18 * I * v}, {0: 3 * v**2 / 2 - ws.rational(1, 8)}, {0: v**3 + 7 * v / 4}],
        [{2: ws.rational(72, 5) * I * v}, {0: ws.rational(3, 10) * I * (12 * v**2 - 1)},
         {0: -2 * v**3 / 5 - v / 10}, {0: (-48 * v**4 - 72 * v**2 + 1) / 160}],
        [{2: -360 * I * v * h2 - 360 - 60 * I * h3}, {0: -90 * v - ws.rational(15, 2) * I * (12 * v**2 - 1) * h2},
         {0: ws.rational(5, 6) * (3 * (4 * v**3 + v) * h2 - 4 * I * (3 * v**2 + 1))},
         {0: ws.rational(5, 32) * ((48 * v**4 + 72 * v**2 - 1) * h2 - 4 * I * v * (12 * v**2 + 19))}],
        [{}, {}, {}, {0: -I / 6}],
    ]
    return [[GS({k: E.canonical(c) for k, c in rows[i][a].items()}) for i in range(4)] for a in range(4)]


def mat_vec_chi(P):
    """P^a = chi^{ab} P_b."""
    return [gsum([P[b].scale(_e(CHI[a][b])) for b in range(4) if CHI[a][b]]) for a in range(4)]


# ----------------------------------------------------------------- equation helpers

def decompose(expr, variables):
    """{(exponents...): coefficient} of an expression polynomial (Laurent) in the variables."""
    expr = ws.expand(expr)
    out = {}
    n = ws.term_count(expr)
    terms = ws.terms(expr, 0, n) if expr.kind == "add" else [expr]
    for t in terms:
        exps = [0] * len(variables)
        rest = []
        for f in (t.args if t.kind == "mul" else [t]):
            hit = False
            for k, x in enumerate(variables):
                if f == x:
                    exps[k] += 1
                    hit = True
                elif f.kind == "pow" and f.args[0] == x:
                    exps[k] += int(f.args[1].to_python())
                    hit = True
            if not hit:
                rest.append(f)
        out.setdefault(tuple(exps), []).append(ws.mul(*rest) if rest else ws.number(1))
    return {k: ws.add(*v) for k, v in out.items()}


def _lam_degree(e, unknowns, lam):
    return ws.degree(ws.expand(ws.substitute(e, {x: lam * x for x in unknowns})), lam)


def solve_system(eqs, unknowns, label=""):
    """Solve equations that become linear once earlier solutions are substituted.

    Linear equations (after clearing denominators) are solved with solve_linear, their
    solution is substituted into the rest, and so on (the prototype's sequential Solve)."""
    lam = ws.symbol("lambdascale")
    unknowns = list(unknowns)
    eqs = [e for e in eqs if e != 0]
    sol = {}
    while eqs:
        lin, rest = [], []
        for e in eqs:
            num = ws.fraction(ws.together(e))[0]
            us = [x for x in unknowns if x in ws.free_symbols(num)]
            if not us:
                if num != 0:
                    raise ArithmeticError(f"{label}: inconsistent equation {num} = 0")
                continue
            (lin if _lam_degree(num, us, lam) <= 1 else rest).append(num)
        if not lin:
            if rest:
                raise ArithmeticError(f"{label}: {len(rest)} equations stay nonlinear, e.g. {rest[0]}")
            break
        vars_ = [x for x in unknowns if any(x in ws.free_symbols(e) for e in lin)]
        s = ws.solve_linear(lin, vars_)
        if not s.consistent:
            raise ArithmeticError(f"{label}: inconsistent linear system")
        s = {k: E.canonical(v) for k, v in s.items()}
        sol = {k: E.canonical(ws.substitute(v, s)) for k, v in sol.items()}
        sol.update(s)
        unknowns = [x for x in unknowns if x not in s]
        eqs = [e for e in (E.canonical(ws.substitute(r, s)) for r in rest) if e != 0]
    return sol


class _SmallU:
    """Laurent expansions at u = 0 of F(u + I), for F in EtaAlgebra canonical form (words at the
    base point u). Word by word: each eta(u + I, w) is expanded once (EtaAlgebra.small_u does
    not cache per word, and divergent words are costly), and multiplied by the expansion of
    its rational coefficient."""

    def __init__(self, upw):
        self.upw = upw
        self.words = {}

    def word(self, w, order):
        hit = self.words.get(w)
        if hit is None or hit[0] < order:
            s = E.small_u(ws.eta(u + I, *w), order=order, reduce=False)   # reduced later, per equation
            self.words[w] = (order, {int(q): c for q, c in s.terms()})
        return self.words[w][1]

    def shifted(self, F, order):
        """{power: coefficient} of F(u + I) at u = 0 through u^order."""
        out = {}
        for coef, words in E.terms(F):
            s = ws.series(ws.substitute(coef, {u: u + I}), u, 0, order)
            c = {int(q): x for q, x in s.terms()}
            if not c:
                continue
            if not words:
                ser = {0: ws.number(1)}
            else:
                ((sh, w),) = words
                assert sh == 0, "words must sit at the base point u"
                ser = self.word(w, order - min(c))
            for i, a in c.items():
                for j, b in ser.items():
                    if i + j <= order:
                        out.setdefault(i + j, []).append(a * b)
        return {k: ws.add(*v) for k, v in out.items()}


# ----------------------------------------------------------------- the pipeline

class KonishiQSC:
    def __init__(self, max_order, check=False, verbose=False):
        self.max_order = max_order
        self.check = check
        self.verbose = verbose
        self.Sl = {}
        self.timings = {}
        t = time.perf_counter()
        self.P_full = p_functions(max_order)
        self.Pt_full = p_functions(max_order, tilde=True)
        self.Q0 = qdn0()
        # Q0(u + i)^-1 = (chi Q0(u + i) chi)^T, reduced to the base point u (``invpp0``)
        chiQchi = [[gsum([self.Q0[b][c].scale(_e(CHI[a][b] * CHI[c][d]))
                          for b in range(4) for c in range(4) if CHI[a][b] and CHI[c][d]])
                    for d in range(4)] for a in range(4)]
        self.invpp0 = [[chiQchi[d][a].map(lambda e: E.shift(e, I)) for d in range(4)] for a in range(4)]
        self.qdn = [self.Q0]
        P0 = [p.trunc(0 if a else 2) for a, p in enumerate(self.P_full)]
        self.Qs = self._qs(P0, self.Q0, 2)
        self.timings["setup"] = time.perf_counter() - t

    def log(self, *a):
        if self.verbose:
            print(*a, flush=True)

    # -- helpers
    def _apply_Sl(self, m):
        return [[x.subs(self.Sl) for x in row] for row in m]

    def _qdn_sum(self, upto):
        return [[gsum([self.qdn[n][a][i] for n in range(upto + 1)]) for i in range(4)] for a in range(4)]

    def _qs(self, P, Q, top):
        """Q_i = -P^a Q_{a|i}(u - i/2) through g^top."""
        Pup = mat_vec_chi(P)
        return [gsum([Pup[a].mul(Q[a][i], top) for a in range(4) if Pup[a].c]).trunc(top).__neg__()
                for i in range(4)]

    def _residual(self, Q, P, top):
        """Q(u + i) - Q(u) + P_a P^b Q_b, entry by entry, through g^top."""
        Qs = self._qs(P, Q, top)
        lhs = [[Q[a][i].map(lambda e: E.shift(e, I)) - Q[a][i] for i in range(4)] for a in range(4)]
        rhs = [[P[a].mul(-Qs[i], top) for i in range(4)] for a in range(4)]
        return [[lhs[a][i] + rhs[a][i] for i in range(4)] for a in range(4)], Qs

    # -- Iterate[ord]
    def iterate(self, ord_):
        t = time.perf_counter()
        n = ord_ // 2
        QDN = self._apply_Sl(self._qdn_sum(n - 1))
        P = [p.trunc(ord_).subs(self.Sl) for p in self.P_full]
        res, _ = self._residual(QDN, P, ord_)
        dS = [[(-res[a][i]).trunc(ord_) for i in range(4)] for a in range(4)]
        # dSi = (invpp0 . dS)^T ; Bs = Sigma[dSi] + g^ord bb(ord)
        Bs = [[None] * 4 for _ in range(4)]
        for a in range(4):
            for c in range(4):
                dsi = gsum([dS[b][a].mul(self.invpp0[c][b], ord_) for b in range(4)
                            if dS[b][a].c and self.invpp0[c][b].c])
                Bs[a][c] = dsi.map(E.Sigma) + GS.const(bb(ord_, a + 1, c + 1), ord_)
        # qdn[ord/2] = Q0 . Bs^T
        new = [[gsum([self.Q0[a][b].mul(Bs[c][b], ord_) for b in range(4) if self.Q0[a][b].c])
                for c in range(4)] for a in range(4)]
        self.qdn.append(new)
        QDN = self._qdn_sum(n)
        if self.check:
            res, self.Qs = self._residual(QDN, P, ord_)
            bad = [(a, i, k) for a in range(4) for i in range(4) for k, v in res[a][i].c.items() if k < ord_]
            assert not bad, f"iteration residual at {bad[:4]}"
        else:
            self.Qs = self._qs(P, QDN, ord_)
        self.timings[("iterate", ord_)] = time.perf_counter() - t

    # -- Purification[ord]
    def purify(self, ord_):
        t = time.perf_counter()
        D = delta_series(ord_ + 2)
        gam = (D - 4).trunc(ord_ + 2)
        B = bbs_coefficients(ord_ + 2)
        BBB = [-B[0], -B[1], GS.const(1), GS.const(-1)]
        resc = [-2, 0, 0, 2]
        p0 = [1, 2, -3, -2]                       # Mhat_i - 1 at Delta = 4
        sig = [1, 1, -1, -1]                      # u^(Mhat_i - 1) = u^p0 exp(sig (Delta - 4)/2 log u)
        eqs = []
        for i in range(4):
            Lexp = gexp(gam.scale(sig[i] * ws.rational(1, 2) * LU), ord_ + 2)
            qasm = BBB[i].shift(resc[i]).mul(Lexp, ord_ + 4)
            v = qasm.valuation()
            top = ord_ - v
            inv = qasm.shift(-v).inverse(top).scale(u ** (-p0[i]))
            qexp = {}
            for k, c in self.Qs[i].subs(self.Sl).c.items():
                s = E.large_u(c, order=LARGE_U_ORDER - p0[i])
                qexp[k] = ws.add(*[ws.replace(cf, ws.log(u), LU) * u ** (-int(q)) for q, cf in s.terms()])
            ratio = GS(qexp).mul(inv.shift(-v), top, simplify=ws.expand)
            for k in range(0, top + 1):
                r = ratio[k] - (1 if k == 0 else 0)
                for (eu, el), cf in decompose(r, [u, LU]).items():
                    if eu < -LARGE_U_ORDER:
                        continue
                    if (el == 0 and (eu >= 0 or eu % 2)) or 1 <= el <= ord_:
                        eqs.append(cf)
        QDN = self._apply_Sl(self._qdn_sum(ord_ // 2))
        syms = set()
        for row in QDN:
            for x in row:
                syms |= x.free_symbols()
        bbs = sorted((s for s in syms if s.name.startswith(("bb", "delta"))), key=lambda s: s.name)
        eqs = [E.canonical(ws.substitute(e, self.Sl)) for e in eqs]
        sol = self._solve(eqs, bbs, f"purification {ord_}")
        self.timings[("purify", ord_)] = time.perf_counter() - t
        return sol

    def _solve(self, eqs, unknowns, label):
        eqs = [e for e in eqs if e != 0]
        self.log(f"  {label}: {len(eqs)} equations, {len(unknowns)} unknowns")
        sol = solve_system(eqs, unknowns, label)
        self._update(sol)
        return sol

    def _update(self, sol):
        if not sol:
            return
        self.Sl = {k: E.canonical(ws.substitute(v, sol)) for k, v in self.Sl.items()}
        self.Sl.update(sol)
        self.qdn = [self._apply_Sl(q) for q in self.qdn]
        self.Qs = [q.subs(self.Sl) for q in self.Qs]

    # -- GluingAll[pwu, ord]
    def glue(self, ord_, upw=UPW):
        t = time.perf_counter()
        QDN = self._apply_Sl(self._qdn_sum(ord_ // 2))
        Pt = [p.trunc(ord_).subs(self.Sl) for p in self.Pt_full]
        w = [gsum([Pt[a].scale(_e(CHI[a][b])) for a in range(4) if CHI[a][b]]) for b in range(4)]
        sm = _SmallU(upw)
        # Q~_i = -P~^b Q_{b|i}(u + i/2) = (P~ chi)_b QDN_{b i}(u + i), expanded at u = 0
        qt_from_p_small = []
        for i in range(4):
            acc = {}
            for b in range(4):
                for kw, ew in w[b].c.items():
                    pw = decompose(ew, [u])                       # P~ coefficients: Laurent polynomials
                    lowest = min(e for (e,) in pw)
                    for kq, eq in QDN[b][i].c.items():
                        if kq + kw <= ord_:
                            sq = sm.shifted(eq, upw - lowest)
                            acc.setdefault(kq + kw, []).extend(
                                a * c * u ** (p + q) for (p,), a in pw.items() for q, c in sq.items() if p + q <= upw)
            qt_from_p_small.append(GS({k: ws.expand(ws.add(*v)) for k, v in acc.items()}))
        del acc
        # alpha Q_3(-u), -alpha Q_4(-u), Q_1(-u)/alpha, -Q_2(-u)/alpha; Q_i(u) is first written
        # through eta(u + I, w) and explicit poles (``//. etapp[u]``): small_u cannot expand
        # divergent words such as eta(u, 1) at their pole u = 0.
        al = GS({2 + 2 * k: alpha(k) for k in range(ord_ + 5)})
        alinv = al.inverse(max(10, ord_))
        Qs = [q.trunc(ord_).subs(self.Sl) for q in self.Qs]
        Qsmall = [Qs[j].map(lambda e: ws.add(*[c * (-u) ** k for k, c in sm.shifted(E.shift(e, -I), upw).items()]))
                  for j in range(4)]
        qt_glue = [al.mul(Qsmall[2], ord_, ws.expand), -al.mul(Qsmall[3], ord_, ws.expand),
                   alinv.mul(Qsmall[0], ord_, ws.expand), -alinv.mul(Qsmall[1], ord_, ws.expand)]
        sols = {}
        for nnn in range(0, ord_ - 1, 2):
            eqs = []
            for i in range(4):
                d = ws.substitute(qt_glue[i][nnn] - qt_from_p_small[i][nnn], {**self.Sl, **sols} if sols else self.Sl)
                d = ws.zeta_reduce(ws.expand(d))
                for (eu,), cf in decompose(d, [u]).items():
                    if eu <= upw:
                        eqs.append(cf)
            unknowns = sorted({s for e in eqs for s in ws.free_symbols(e) if is_unknown(s)}, key=lambda s: s.name)
            s = solve_system(eqs, unknowns, f"gluing {ord_}, g^{nnn}")
            self.log(f"  gluing {ord_}, g^{nnn}: {len(eqs)} equations, solved {len(s)}")
            sols = {k: E.canonical(ws.substitute(v, s)) for k, v in sols.items()}
            sols.update(s)
        self._update(sols)
        self.timings[("glue", ord_)] = time.perf_counter() - t

    def delta(self):
        """Delta through the orders fixed so far: {power of g: coefficient}."""
        out = {0: ws.number(4), 2: ws.number(12)}
        for n in range(2, CUTCD + 1):
            d = self.Sl.get(delta(n))
            if d is not None and not any(is_unknown(s) for s in ws.free_symbols(d)):
                out[2 * n] = ws.zeta_reduce(d, "zeta")
        return out

    def run(self):
        for o in range(2, self.max_order + 1, 2):
            self.iterate(o)
            self.purify(o)
            self.glue(o)
            self.log(f"order {o}: Delta = {self.delta()}  timings {[round(self.timings[(s, o)], 2) for s in ('iterate', 'purify', 'glue')]}")
        return self.delta()


def konishi_delta(order, verbose=False, check=False):
    """Delta through g^(order + 2) for even order >= 2."""
    k = KonishiQSC(order, check=check, verbose=verbose)
    return k.run(), k


if __name__ == "__main__":
    order = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 2
    t0 = time.perf_counter()
    d, k = konishi_delta(order, verbose=True)
    print("Delta =", " + ".join(f"({c}) g^{p}" for p, c in sorted(d.items())))
    print(f"total {time.perf_counter() - t0:.1f} s")
