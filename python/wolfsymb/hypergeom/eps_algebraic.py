"""Epsilon expansions of pFq at half-integer base points (HG4 follow-up; gate H-B16).

At half-integer base points the coefficients F_k(z) of F(a0 + alpha eps; b0 + beta eps; z) are not HPLs in z: the
local exponents at 0 (1 - b_j0) or at 1 (s0 = sum b0 - sum a0) are half-integers, and the coefficients live on the
double cover where sqrt(z), sqrt(1 - z) or sqrt(z (1 - z)) is single-valued (Kalmykov, Ward, Yost,
hep-th/0612240, 0707.3654; Davydychev, Kalmykov hep-th/0303162; Huber, Maitre, HypExp 2). One of three rational
changes of variable z = phi(u) (phi(0) = 0) makes every coefficient a combination of rational functions of u times
Goncharov polylogarithms G(a_1, ..., a_n; u) with letters in a three-letter alphabet:

=========  ==========================  ===================================  =========  ===========================
map        z = phi(u)                  u(z)                                 letters    single-valued
=========  ==========================  ===================================  =========  ===========================
``y``      4 y / (1 + y)^2             (1 - sqrt(1-z)) / (1 + sqrt(1-z))    0, 1, -1   sqrt(1 - z)  (half s0)
``t``      t^2                         sqrt(z)                              0, 1, -1   sqrt(z)  (half 1 - b_j0)
``w``      -w^2 / (4 (1 - w))          2 z - 2 sqrt(z^2 - z)                0, 1, 2    sqrt(z (1 - z))  (both)
=========  ==========================  ===================================  =========  ===========================

(``w`` = 1 - y_KWY with Kalmykov-Ward-Yost's y = (sqrt(z-1) - sqrt(z))/(sqrt(z-1) + sqrt(z)); an extra global factor
sqrt(1 - z) covers functions such as arcsin(sqrt z)/sqrt z = sqrt(1 - z) * arcsin(sqrt z)/sqrt(z (1 - z)).)

Method (as for integer base points, epsilon.py): the exact Taylor coefficients of F_k(phi(u)) (the series
coefficients c_n(eps) composed with phi) are matched by the ansatz sum r(u) G(w; u) (words not ending in 0,
prefactors u^m and (1 - u/a)^(-j)) by modular linear algebra, CRT and rational reconstruction; the candidate is then

1. verified exactly on the first R Taylor coefficients (R beyond twice every indicial root at 0), and
2. certified by the eps-hierarchy sum_m (P_m(theta) - z Q_m(theta)) F_(K-m) = 0 as an exact identity in u
   (theta = (phi/phi') d/du, plus the logarithmic derivative of the sqrt(1 - z) factor; dG(a, w; u)/du =
   G(w; u)/(u - a); G-words not ending in 0 are linearly independent over rational functions, so the identity is
   checked word by word on exact rational functions).

1 + 2 prove the candidate IS F_k: the difference solves the homogeneous equation at u = 0 and vanishes beyond its
largest indicial root. The closed forms are valid on the whole principal sheet: u(z) maps C minus [1, oo) into the
domain where the polylogarithms of the alphabet are analytic, and the candidate is invariant under the deck
transformation of phi (it equals F_k(phi(u)) near u = 0), so any determination of the square roots gives the same
value. The elliptic families (e.g. 2F1(1/2, 1/2; 1; z)) have no such form: the fit fails and the expansion stays
holonomic.
"""

from __future__ import annotations

import math
from fractions import Fraction
from itertools import product as _iproduct

from .. import api
from ..api import number

F0, F1 = Fraction(0), Fraction(1)


# ============================================================================================== maps


class _Map:
    """z = phi(u): the letters, phi, rho = phi/phi' and (optional) the log-derivative kappa of the sqrt(1 - z)
    factor, theta_z sqrt(1 - z) = kappa sqrt(1 - z), as rational functions of u (_RF)."""

    def __init__(self, name, letters, phi, rho, kappa, degree):
        self.name, self.letters, self.phi, self.rho, self.kappa, self.degree = name, letters, phi, rho, kappa, degree

    def mul_phi(self, g: list, N: int, inv) -> list:
        """phi(u) * g(u) truncated to N terms; arithmetic through the callable ``inv`` (exact or mod p)."""
        add, mul, k = inv
        if self.name == "y":                         # 4 y / (1 + y)^2: two divisions by (1 + y)
            h = list(g[:N])
            for _ in range(2):
                for n in range(1, len(h)):
                    h[n] = add(h[n], mul(h[n - 1], -1))
            out = [k(0)] + [mul(x, 4) for x in h[:N - 1]]
        elif self.name == "t":
            out = [k(0), k(0)] + list(g[:N - 2])
        else:                                        # -w^2 / (4 (1 - w)): prefix sums, shift by 2
            h = list(g[:N - 2])
            for n in range(1, len(h)):
                h[n] = add(h[n], h[n - 1])
            out = [k(0), k(0)] + [mul(x, Fraction(-1, 4)) for x in h]
        out += [k(0)] * (N - len(out))
        return out[:N]

    def u_expr(self, z):
        s = api.sqrt
        if self.name == "y":
            r = s(1 - z)
            return (1 - r) / (1 + r)
        if self.name == "t":
            return s(z)
        return 2 * z - 2 * s(z ** 2 - z)

    def describe(self) -> str:
        return {"y": "u = (1 - sqrt(1 - z))/(1 + sqrt(1 - z)), z = 4u/(1 + u)^2",
                "t": "u = sqrt(z), z = u^2",
                "w": "u = 2z - 2 sqrt(z^2 - z), z = -u^2/(4(1 - u))"}[self.name]


# ============================================================================================== rational functions


class _RF:
    """P(u) / (u^i prod_a (1 - u/a)^(J[a])) with Fraction coefficients (P low to high)."""

    __slots__ = ("P", "i", "J")

    def __init__(self, P, i=0, J=None):
        P = list(P)
        while P and P[-1] == 0:
            P.pop()
        self.P, self.i = P, i
        self.J = {a: j for a, j in (J or {}).items() if j}

    def _lift(self, i, J):
        P = [F0] * (i - self.i) + self.P
        for a, j in J.items():
            for _ in range(j - self.J.get(a, 0)):
                P = _pmul(P, [F1, -F1 / a])
        return P

    def __add__(self, o):
        i = max(self.i, o.i)
        J = {a: max(self.J.get(a, 0), o.J.get(a, 0)) for a in set(self.J) | set(o.J)}
        return _RF(_padd(self._lift(i, J), o._lift(i, J)), i, J)

    def __mul__(self, o):
        if not isinstance(o, _RF):
            return _RF([c * o for c in self.P], self.i, self.J)
        J = dict(self.J)
        for a, j in o.J.items():
            J[a] = J.get(a, 0) + j
        return _RF(_pmul(self.P, o.P), self.i + o.i, J)

    def deriv(self) -> "_RF":
        # (P/D)' = P'/D - i P/(u D) + sum_a (J_a / a) P / ((1 - u/a) D)
        dP = [c * k for k, c in enumerate(self.P)][1:]
        out = _RF(dP, self.i, self.J)
        if self.i:
            out = out + _RF([-c * self.i for c in self.P], self.i + 1, self.J)
        for a, j in self.J.items():
            J = dict(self.J)
            J[a] = j + 1
            out = out + _RF([c * j / a for c in self.P], self.i, J)
        return out

    def is_zero(self) -> bool:
        return not self.P


def _pmul(p, q):
    if not p or not q:
        return []
    r = [F0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        if x:
            for j, y in enumerate(q):
                r[i + j] += x * y
    return r


def _padd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else F0) + (q[i] if i < len(q) else F0) for i in range(n)]


MAPS = {
    "y": _Map("y", (F0, F1, -F1), _RF([F0, Fraction(4)], 0, {-F1: 2}), _RF([F0, F1, F1], 0, {F1: 1}), None, 1),
    "t": _Map("t", (F0, F1, -F1), _RF([F0, F0, F1]), _RF([F0, Fraction(1, 2)]),
              _RF([F0, F0, Fraction(-1, 2)], 0, {F1: 1, -F1: 1}), 2),
    "w": _Map("w", (F0, F1, Fraction(2)), _RF([F0, F0, Fraction(-1, 4)], 0, {F1: 1}),
              _RF([F0, Fraction(1, 2), Fraction(-1, 2)], 0, {Fraction(2): 1}),
              _RF([F0, F0, Fraction(1, 8)], 0, {Fraction(2): 2}), 2),
}


# ============================================================================================== functions sum r G(w)


def _inv_letter(a) -> _RF:
    """1/(u - a)."""
    if a == 0:
        return _RF([F1], 1)
    return _RF([-F1 / a], 0, {a: 1})


def _fn_add(f, g, s=F1):
    out = dict(f)
    for w, r in g.items():
        rr = r * s if s != 1 else r
        out[w] = out[w] + rr if w in out else rr
    return {w: r for w, r in out.items() if not r.is_zero()}


def _fn_mul(f, r: _RF):
    return {w: x * r for w, x in f.items()}


def _fn_theta(f, mp: _Map, sigma: bool):
    """theta_z f = rho d/du f (+ kappa f with the sqrt(1 - z) factor)."""
    out = {}
    for w, r in f.items():
        out = _fn_add(out, {w: r.deriv() * mp.rho})
        if w:
            out = _fn_add(out, {w[1:]: r * _inv_letter(w[0]) * mp.rho})
        if sigma:
            out = _fn_add(out, {w: r * mp.kappa})
    return out


def _apply_poly(poly, f, mp, sigma):
    out, cur = {}, dict(f)
    for k, c in enumerate(poly):
        if k:
            cur = _fn_theta(cur, mp, sigma)
        if c != 0:
            out = _fn_add(out, cur, Fraction(c))
    return out


def _fit_to_fn(fit: dict) -> dict:
    f = {}
    for (pr, w), c in fit.items():
        if pr[0] == "u":
            m = pr[1]
            r = _RF([F0] * m + [c]) if m >= 0 else _RF([c], -m)
        else:
            r = _RF([c], 0, {pr[1]: pr[2]})
        f = _fn_add(f, {w: r})
    return f


def hierarchy_identity(data, fns: dict, val: int, top: int, mp: _Map, sigma: bool) -> bool:
    """sum_m (P_m(theta) - z Q_m(theta)) F_(K-m) == 0 exactly in u for K = val .. top (numeric directions)."""
    from .epsilon import _eps_operator_coeffs
    P, Q = _eps_operator_coeffs(data, top)
    for K in range(val, top + 1):
        tot = {}
        for m in range(0, K - val + 1):
            f = fns.get(K - m)
            if not f:
                continue
            if m in P:
                tot = _fn_add(tot, _apply_poly(P[m], f, mp, sigma))
            if m in Q:
                tot = _fn_add(tot, _fn_mul(_apply_poly(Q[m], f, mp, sigma), mp.phi), -F1)
        if tot:
            return False
    return True


# ============================================================================================== Taylor data


def _words(letters, W: int) -> list:
    nz = [a for a in letters if a != 0]
    out = [()]
    for L in range(1, W + 1):
        for w in _iproduct(letters, repeat=L - 1):
            for a in nz:
                out.append(tuple(w) + (a,))
    return out


class _Arith:
    """Exact (p = None) or modular arithmetic for the Taylor tables."""

    def __init__(self, p=None):
        self.p = p
        self._inv = {}
        self._frac = {}

    def k(self, x):
        if self.p is None:
            return Fraction(x)
        if isinstance(x, int):
            return x % self.p
        if x.denominator == 1:
            return x.numerator % self.p
        v = self._frac.get(x)
        if v is None:
            v = x.numerator % self.p * pow(x.denominator % self.p, self.p - 2, self.p) % self.p
            if len(self._frac) < 100000:
                self._frac[x] = v
        return v

    def add(self, x, y):
        return x + y if self.p is None else (x + y) % self.p

    def mul(self, x, c):
        if self.p is None:
            return x * c
        if not isinstance(c, int):
            c = self.k(c)
        return x * c % self.p

    def inv_int(self, n: int):
        if self.p is None:
            return Fraction(1, n)
        v = self._inv.get(n)
        if v is None:
            v = self._inv[n] = pow(n % self.p, self.p - 2, self.p)
        return v

    def ops(self):
        return (self.add, self.mul, self.k)


def g_table(words, N: int, ar: _Arith) -> dict:
    """Taylor coefficients g[0..N-1] of G(w; u): G(a, w') = int_0^u G(w'; t) dt/(t - a)."""
    zero = ar.k(0)
    memo = {(): [ar.k(1)] + [zero] * (N - 1)}

    def get(w):
        if w in memo:
            return memo[w]
        inner = get(w[1:])
        a = w[0]
        g = [zero] * N
        if a == 0:
            for n in range(1, N):
                if inner[n]:
                    g[n] = ar.mul(inner[n], ar.inv_int(n))
        else:
            ia = ar.k(1 / a)
            d = zero                                 # d = inner/(u - a): d_n = (d_(n-1) - inner_n)/a
            for n in range(0, N - 1):
                d = ar.mul(ar.add(d, ar.mul(inner[n], -1)), ia)
                g[n + 1] = ar.mul(d, ar.inv_int(n + 1))
        memo[w] = g
        return g
    return {w: get(w) for w in words}


def _column(pref, g: list, lo: int, N: int, ar: _Arith) -> list:
    """Laurent coefficients n = lo .. N-1 of pref * G."""
    zero = ar.k(0)
    if pref[0] == "u":
        m = pref[1]
        return [g[n - m] if 0 <= n - m < len(g) else zero for n in range(lo, N)]
    _, a, j = pref
    h = list(g[:N]) + [zero] * max(0, N - len(g))
    ia = ar.k(1 / a)
    for _ in range(j):                               # (1 - u/a)^(-1): h_n += h_(n-1)/a
        for n in range(1, N):
            h[n] = ar.add(h[n], ar.mul(h[n - 1], ia))
    return [zero] * (-lo if lo < 0 else 0) + h[max(lo, 0):N]


def compose_targets(zseries: list, mp: _Map, N: int, ar: _Arith, sigma: bool) -> list:
    """Taylor coefficients (N terms) of f(phi(u)) / (sqrt(1 - z) if sigma) from the z-coefficients (Horner)."""
    zs = [ar.k(c) for c in zseries]
    if sigma:                                       # times (1 - z)^(-1/2): binomial(2n, n)/4^n
        nz = len(zs)
        b = [ar.k(1)]
        for n in range(1, nz):
            b.append(ar.mul(b[-1], Fraction(2 * n - 1, 2 * n)))
        zs = [_dot(zs[:n + 1], b[n::-1], ar) for n in range(nz)]
    ops = ar.ops()
    S = [ar.k(0)] * N
    for c in reversed(zs):
        S = mp.mul_phi(S, N, ops)
        S[0] = ar.add(S[0], c)
    return S


def _dot(x, y, ar):
    if ar.p is None:
        return sum((a * b for a, b in zip(x, y) if a and b), F0)
    return sum(a * b for a, b in zip(x, y)) % ar.p


# ============================================================================================== modular solver


def _solve_mod_multi(A, Bs, p):
    """Solutions over F_p of A x = b for every rhs column b in Bs (free variables 0); None if inconsistent."""
    import numpy as np
    m, n, r = len(A), len(A[0]), len(Bs)
    M = np.zeros((m, n + r), dtype=np.int64)
    M[:, :n] = np.array(A, dtype=np.int64) % p
    for k, b in enumerate(Bs):
        M[:, n + k] = np.array(b, dtype=np.int64) % p
    row, piv = 0, []
    for col in range(n):
        if row >= m:
            break
        nzr = np.nonzero(M[row:, col])[0]
        if nzr.size == 0:
            continue
        rr = row + int(nzr[0])
        if rr != row:
            M[[row, rr]] = M[[rr, row]]
        M[row] = (M[row] * pow(int(M[row, col]), p - 2, p)) % p
        others = np.nonzero(M[:, col])[0]
        others = others[others != row]
        if others.size:
            f = M[others, col].reshape(-1, 1)
            M[others] = (M[others] - (f * M[row]) % p) % p
        piv.append(col)
        row += 1
    if row < m and np.any(M[row:, n:] % p):
        return None
    sols = []
    for k in range(r):
        x = [0] * n
        for i, col in enumerate(piv):
            x[col] = int(M[i, n + k])
        sols.append(x)
    return sols, piv


def _ratrec(a, m):
    from .epsilon import _ratrec as rr
    return rr(a, m)


def fit_ansatz(targets_fn, columns_fn, nunk: int, ncheck: int, exact_targets, exact_cols, max_primes: int = 12):
    """Solve sum_j x_j col_j = target for several targets by modular elimination (targets_fn(p), columns_fn(p): the
    rows mod p), CRT and rational reconstruction; each candidate is verified exactly on the first ``ncheck`` rows
    (exact_targets: lists of Fractions, exact_cols: per column a list of Fractions) and modulo one further prime on
    all rows. Returns a list of solutions (Fraction lists) or None."""
    from .epsilon import _PRIMES
    primes = list(_PRIMES)
    sols, mod, piv0, last = None, 1, None, None
    used = 0
    for p in primes:
        if used >= max_primes:
            break
        A = columns_fn(p)
        Bs = targets_fn(p)
        res = _solve_mod_multi(A, Bs, p)
        if res is None:
            return None
        x, piv = res
        if piv0 is None:
            piv0 = piv
        elif piv != piv0:
            continue
        used += 1
        if sols is None:
            sols, mod = x, p
        else:
            inv = pow(mod % p, p - 2, p)
            sols = [[s + mod * (((xi - s) * inv) % p) for s, xi in zip(S, X)] for S, X in zip(sols, x)]
            mod *= p
        cand = [[_ratrec(s, mod) for s in S] for S in sols]
        if any(c is None for S in cand for c in S):
            continue
        if cand != last:
            last = cand
            continue                                 # stable over two primes before the exact checks
        # exact check on the first rows
        ok = True
        for S, tgt in zip(cand, exact_targets):
            for i in range(ncheck):
                if sum((S[j] * exact_cols[j][i] for j in range(nunk) if S[j] and exact_cols[j][i]), F0) != tgt[i]:
                    ok = False
                    break
            if not ok:
                break
        if not ok:
            continue
        # one more prime on all rows
        q = 2147483179
        Aq, Bq = columns_fn(q), targets_fn(q)
        for S, b in zip(cand, Bq):
            xs = [s.numerator % q * pow(s.denominator % q, q - 2, q) % q for s in S]
            for row, bi in zip(Aq, b):
                if sum(v * x for v, x in zip(row, xs) if v and x) % q != bi % q:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return cand
    return None


# ============================================================================================== the expansion


def _prefactors(mp: _Map, I: int, P: int, J: int) -> list:
    return [("u", m) for m in range(-I, P + 1)] + [("a", a, j) for a in mp.letters if a != 0 for j in range(1, J + 1)]


def candidates(data) -> list:
    """(map, sigma) pairs to try, from the half-integer structure of the base point."""
    def half(x):
        return x.denominator == 2
    s0 = sum(b0 for b0, _ in data["b"]) - sum(a0 for a0, _ in data["a"])
    at0 = any(half(Fraction(1) - b0) for b0, _ in data["b"])
    at1 = half(s0)
    if at1 and not at0:
        order = [("y", False), ("t", True), ("w", False)]
    elif at0 and not at1:
        order = [("t", False), ("w", True), ("y", False)]
    elif at0 and at1:
        order = [("w", False), ("w", True), ("t", True)]
    else:
        order = [("y", False), ("t", False), ("w", False), ("w", True)]
    return order


def expand(data, val: int, order: int, syms, max_unknowns: int = 1400, max_weight: int | None = None,
           certify: bool = True, log=None):
    """Try the maps; returns dict(map, sigma, fits {k: {mon: fit}}, trust, notes) or None."""
    from .epsilon import _coefficient_series
    numeric = not syms
    roots = [Fraction(1) - b0 for b0, _ in data["b"]] + [F0]
    maxroot = max(int(math.ceil(float(r))) for r in roots)
    for name, sigma in candidates(data):
        mp = MAPS[name]
        res = _expand_with(data, val, order, mp, sigma, maxroot, max_unknowns, max_weight, _coefficient_series)
        if res is None:
            continue
        fits = res
        top = max(fits)
        trust = "numerically_crosschecked"
        notes = [f"variable change {mp.describe()}" + (", global factor sqrt(1 - z)" if sigma else "")]
        if top < order:
            notes.append(f"F_k for k > {top}: beyond the ansatz size limit ({max_unknowns} unknowns): holonomic")
        if certify and numeric:
            fns = {k: _fit_to_fn(f.get((), {})) for k, f in fits.items()}
            if hierarchy_identity(data, fns, val, top, mp, sigma):
                trust = "symbolically_certified"
            else:
                notes.append("the eps-hierarchy identity check FAILED: the fit is only crosschecked")
        elif certify:
            if _certify_grid(data, fits, val, top, mp, sigma):
                trust = "symbolically_certified"
            else:
                notes.append("symbolic eps-directions: identity checked on the Taylor coefficients only")
        return dict(map=mp, sigma=sigma, fits=fits, trust=trust, notes=notes)
    return None


def _expand_with(data, val, order, mp, sigma, maxroot, max_unknowns, max_weight, coefficient_series):
    deg = mp.degree
    ncheck = deg * (maxroot + 2) + 20
    fits = {}
    W, (I, P, J) = None, (1, 1, 1)
    cache = {}
    for k in range(val, order + 1):
        found = None
        if W is None:
            schedule = [(w, lev) for w in range(0, 3) for lev in ((1, 1, 1), (2, 2, 2))]
        else:
            schedule = [(W + 1, (I, P, J)), (W + 1, (I + 1, P + 1, J + 1)), (W + 2, (I, P, J))]
        for Wk, lev in schedule:
            if max_weight is not None and Wk > max_weight:
                continue
            words = _words(mp.letters, Wk)
            prefs = _prefactors(mp, *lev)
            U = len(words) * len(prefs)
            if U > max_unknowns:
                continue
            lo = -lev[0]
            N = U + 30 + lo if U + 30 + lo > ncheck else ncheck + 10
            Nz = N // deg + 2
            r = _fit_order(data, k, order, mp, sigma, words, prefs, lo, N, Nz, ncheck, coefficient_series, cache)
            if r is not None:
                found = r
                W, (I, P, J) = Wk, lev
                break
        if found is None:
            break                                    # the higher orders exceed the ansatz limits: partial
        fits[k] = found
    return fits if fits else None


def _fit_order(data, k, order, mp, sigma, words, prefs, lo, N, Nz, ncheck, coefficient_series, cache):
    cs = cache.get("cs")
    if cs is None or len(cs) < Nz:
        cs = cache["cs"] = coefficient_series(data, Nz, order)
    cs = cs[:Nz]
    # exact z-coefficients of eps^k per direction monomial
    monos = set()
    for c in cs:
        monos |= set(c.coeff(k).d.keys())
    if not monos:
        return {}
    monos = sorted(monos)
    zser = {mon: [c.coeff(k).d.get(mon, F0) for c in cs] for mon in monos}
    keys = [(pr, w) for pr in prefs for w in words]
    nunk = len(keys)

    def cols(ar):
        tab = g_table(words, N + 2, ar)
        out = [_column(pr, tab[w], lo, N, ar) for pr, w in keys]
        return out

    def targets(ar, n):
        out = []
        for mon in monos:
            t = compose_targets(zser[mon], mp, n, ar, sigma)
            out.append([ar.k(0)] * (-lo) + t[:n])
        return out

    def columns_fn(p):
        C = cols(_Arith(p))
        return [[C[j][i] for j in range(nunk)] for i in range(N - lo)]

    def targets_fn(p):
        return targets(_Arith(p), N)

    ex = _Arith(None)
    nchk = min(ncheck - lo, N - lo)
    tab = g_table(words, ncheck + 2, ex)
    exact_cols = [_column(pr, tab[w], lo, ncheck, ex)[:nchk] for pr, w in keys]
    exact_t = [t[:nchk] for t in targets(ex, ncheck)]
    sol = fit_ansatz(targets_fn, columns_fn, nunk, nchk, exact_t, exact_cols)
    if sol is None:
        return None
    return {mon: {keys[j]: c for j, c in enumerate(S) if c != 0} for mon, S in zip(monos, sol)}


def _certify_grid(data, fits, val, order, mp, sigma, max_points: int = 200) -> bool:
    """Symbolic directions: the identity is a polynomial in the direction symbols of bounded degree, so it holds
    identically when it holds on the grid {1, ..., D + 1}^n."""
    n = len(data["syms"])
    if any(x < 0 for f in fits.values() for mon in f for x in mon):
        return False
    deg = {k: max([max(mon) if mon else 0 for mon in f] + [0]) for k, f in fits.items()}
    D = 0
    for K in range(val, order + 1):
        for m in range(0, K - val + 1):
            if (K - m) in deg:
                D = max(D, m + deg[K - m])
    if (D + 1) ** n > max_points:
        return False
    for point in _iproduct(range(1, D + 2), repeat=n):
        def ev(pol):
            if isinstance(pol, Fraction):
                return pol
            tot = F0
            for mon, c in pol.d.items():
                t = c
                for x, e in zip(point, mon):
                    t *= Fraction(x) ** e
                tot += t
            return tot
        num = {"syms": [], "a": [(a0, ev(al)) for a0, al in data["a"]], "b": [(b0, ev(be)) for b0, be in data["b"]]}
        fns = {}
        for k, f in fits.items():
            g = {}
            for mon, fit in f.items():
                wgt = F1
                for x, e in zip(point, mon):
                    wgt *= Fraction(x) ** e
                g = _fn_add(g, _fit_to_fn(fit), wgt)
            fns[k] = g
        if not hierarchy_identity(num, fns, val, order, mp, sigma):
            return False
    return True


# ============================================================================================== expressions


def _g_expr(mp: _Map, u, w):
    if not w:
        return number(1)
    if mp.name in ("y", "t"):                        # letters 0, +-1: H(w; u) = (-1)^#1 G(w; u)
        ints = [int(a) for a in w]
        sign = (-1) ** sum(1 for a in ints if a == 1)
        return sign * api.hpl(u, *ints)
    return api.mpl(u, *[api.rational(a.numerator, a.denominator) for a in w])


def fit_expr(fit: dict, mp: _Map, u) -> object:
    terms = []
    for (pr, w), c in fit.items():
        cc = api.rational(c.numerator, c.denominator)
        if pr[0] == "u":
            r = u ** pr[1]
        else:
            a = pr[1]
            r = (1 - u / api.rational(a.numerator, a.denominator)) ** (-pr[2])
        terms.append(cc * r * _g_expr(mp, u, w))
    return api.add(*terms) if terms else number(0)


def limit_at_one(fitk: dict, mp: _Map, syms, u):
    """The value at z = 1 (u = 1 for the maps y, t) of sum_mon mon * sum r(u) G(w; u): the regularized limit of the
    G-words (hyperint.regvalue; Euler sums for the letter -1), reduced by zeta_reduce. None for the map w (u = 2)."""
    from ..hyperint import regvalue
    from .epsilon import _mon_expr, _simp
    if mp.name not in ("y", "t"):
        return None
    D = {}
    for mon, fit in fitk.items():
        me = _mon_expr(mon, syms)
        for (pr, w), c in fit.items():
            cc = api.rational(c.numerator, c.denominator) * me
            if pr[0] == "u":
                r = u ** pr[1]
            else:
                a = pr[1]
                r = (1 - u / api.rational(a.numerator, a.denominator)) ** (-pr[2])
            key = tuple(number(int(a)) for a in w)
            D[key] = _simp(D.get(key, number(0)) + cc * r)
    v = regvalue(D, u, 1)
    return api.zeta_reduce(_simp(v))
