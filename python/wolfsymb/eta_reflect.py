"""Reflection u -> -u of multiple eta functions (exact, MZV coefficients).

    eta(u, s1..sk) = sum_{n1 > ... > nk >= 0} prod_j (u + I n_j)^(-s_j)      (s1 on the largest index)

``eta_reflect(word)`` writes eta(u, word) as

    sum  c_{k,w,a} * per_k(u) * u^(-a) * eta(-u, w)          (form="minus_u", the default)
    sum  c_{k,w}   * per_k(u) * eta(-u + I, w)                 (form="minus_u_plus_i": no powers of 1/u)

with per_0 = 1 and the i-periodic monotangents

    per_k(u) = sum_{n in Z} (u + I n)^(-k) = ((-1)^(k-1)/(k-1)!) d^(k-1)/du^(k-1) [Pi Coth[Pi u]]

(principal value for k = 1, so per_1 = Pi Coth[Pi u]). The coefficients are multiple zeta values of weight
|word| - k - |w| - a, reduced by ``zeta_reduce`` (Data Mine basis, even part in powers of Pi), with EulerGamma
for the regularised zeta(1). The result is linear in the per_k: no products of periodic functions occur.
Depth one: eta(u, s) + (-1)^s eta(-u, s) = per_s(u) + u^(-s).

Algorithm. The regularised multitangent T_s(u) = sum_{n1 > ... > nk in Z} prod (u + I n_j)^(-s_j) is i-periodic.
Splitting each chain at zero,

    T_s(u) = sum_{j=0}^{k} eta(u, s1..sj) * R_{s_{j+1}..s_k}(u),
    R_t(u) = sum_{-1 >= m1 > ... > mr} prod (u + I m)^(-t) = (-1)^{|t|} eta(-u + I, reverse(t)).

The j = k term is eta(u, s), so eta(u, s) = T_s(u) - sum_{j<k} eta(u, s1..sj) R_{s_{j+1}..}(u); the shorter
eta(u, s1..sj) are reflected recursively and products of eta(-u + I, .) words are linearised by the quasi-shuffle.
T_s is reduced to monotangents by Mittag-Leffler: T_s - sum_m c_m per_m is a periodic entire function of at most
logarithmic growth, hence a constant. The c_m come from the principal part at u = 0 (exactly one n_j = 0; the
other factors are Taylor-expanded into MZVs), the constant from the u^0 coefficient there.

Regularisation. Words starting with 1 (eta) and the corresponding divergent multitangents are defined, as in
wolfsymb.eta, by symmetric truncation |n| < N and dropping log N (eta(u, 1) = I psi(-I u)); all sums obey the
quasi-shuffle exactly at finite N and are polynomials in log N, so the regularised values multiply. Regularised
MZVs zeta(1, ...) are the stuffle-regularised ones with zeta(1) = EulerGamma.
"""

from __future__ import annotations

import gc
from fractions import Fraction
from functools import lru_cache
from itertools import product as _iproduct
from math import comb, gcd

from . import _core

__all__ = ["eta_reflect", "eta_reflect_raw", "per_poly", "PERIODIC_HEAD"]

PERIODIC_HEAD = "etaPeriodic"   # etaPeriodic(k, u) = per_k(u)

# ---------------------------------------------------------------- Gaussian integers (re, im)

_ONE = (1, 0)   # all raw coefficients are Gaussian integers (pairs of ints)


def _gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def _ipow(n: int):
    """I^n as a Gaussian rational."""
    return ((1, 0), (0, 1), (-1, 0), (0, -1))[n % 4]


def _gscale(a, q):
    return (a[0] * q, a[1] * q)


# ---------------------------------------------------------------- linear combinations {key: Gaussian rational}

def _add_into(acc: dict, key, c):
    old = acc.get(key)
    if old is None:
        acc[key] = c
    else:
        new = (old[0] + c[0], old[1] + c[1])
        if new[0] == 0 and new[1] == 0:
            del acc[key]
        else:
            acc[key] = new


@lru_cache(maxsize=None)
def _stuffle(a: tuple, b: tuple) -> tuple:
    if not a:
        return ((b, 1),)
    if not b:
        return ((a, 1),)
    return tuple((tuple(w), int(n)) for w, n in _core.eta_stuffle(list(a), list(b)))


def _zmul(x: dict, y: dict) -> dict:
    """Product of two MZV combinations {zeta word: c} (regularised quasi-shuffle)."""
    out: dict = {}
    for wa, ca in x.items():
        for wb, cb in y.items():
            c = _gmul(ca, cb)
            for w, n in _stuffle(wa, wb):
                _add_into(out, w, _gscale(c, n))
    return out


# ---------------------------------------------------------------- Taylor coefficients of the half-lattice sums

def _compositions(d: int, k: int):
    if k == 0:
        if d == 0:
            yield ()
        return
    if k == 1:
        yield (d,)
        return
    for a in range(d + 1):
        for rest in _compositions(d - a, k - 1):
            yield (a,) + rest


@lru_cache(maxsize=None)
def _taylor_pos(a: tuple, d: int):
    """[u^d] sum_{n1>...>nr>=1} prod (u + I n_j)^(-a_j) as {zeta word: c}."""
    out: dict = {}
    pre = _ipow(-(sum(a) + d))
    for al in _compositions(d, len(a)):
        q = 1
        for s, x in zip(a, al):
            q *= (-1) ** x * comb(s + x - 1, x)
        _add_into(out, tuple(s + x for s, x in zip(a, al)), _gscale(pre, q))
    return out


@lru_cache(maxsize=None)
def _taylor_neg(b: tuple, d: int):
    """[u^d] sum_{-1>=m1>...>mr} prod (u + I m_j)^(-b_j) as {zeta word: c} (largest |m| carries b_r)."""
    out: dict = {}
    pre = _ipow(sum(b) + d)          # (-I)^(-n) = I^n
    for al in _compositions(d, len(b)):
        q = 1
        for s, x in zip(b, al):
            q *= (-1) ** x * comb(s + x - 1, x)
        _add_into(out, tuple(s + x for s, x in zip(b, al))[::-1], _gscale(pre, q))
    return out


# ---------------------------------------------------------------- multitangent -> monotangents

@lru_cache(maxsize=None)
def _multitangent(s: tuple):
    """T_s(u) = sum_k C_k per_k(u) (k = 0: constant) as {k: {zeta word: c}}."""
    k = len(s)
    res: dict = {}
    t0: dict = {}
    for j in range(k):                       # n_j = 0 (index j, 0-based)
        a, b, sj = s[:j], s[j + 1:], s[j]
        for tot in range(0, sj + 1):         # [u^tot] (A B): tot = sj - m (m >= 1) or tot = sj (constant)
            acc: dict = {}
            for d1 in range(tot + 1):
                for w, c in _zmul(_taylor_pos(a, d1), _taylor_neg(b, tot - d1)).items():
                    _add_into(acc, w, c)
            if not acc:
                continue
            target = res.setdefault(sj - tot, {}) if tot < sj else t0
            for w, c in acc.items():
                _add_into(target, w, c)
    for j in range(k + 1):                   # no index zero: values at u = 0
        for w, c in _zmul(_taylor_pos(s[:j], 0), _taylor_neg(s[j:], 0)).items():
            _add_into(t0, w, c)
    for m, cm in list(res.items()):          # subtract the u^0 terms of per_m at 0: 2 I^-m zeta(m), m even
        if m >= 2 and m % 2 == 0:
            for w, c in _zmul(cm, {(m,): _gscale(_ipow(-m), 2)}).items():
                _add_into(t0, w, _gscale(c, -1))
    res = {m: c for m, c in res.items() if c}
    if t0:
        res[0] = t0
    return res


# ---------------------------------------------------------------- the reflection

@lru_cache(maxsize=None)
def _reflect(s: tuple):
    """eta(u, s) = sum C_{k,w} per_k(u) eta(-u + I, w) as a tuple of ((k, w), {zeta word: c})."""
    if not s:
        return (((0, ()), {(): _ONE}),)
    res: dict = {}
    for m, c in _multitangent(s).items():
        res[(m, ())] = dict(c)
    for j in range(len(s)):
        t = s[j:]
        v = t[::-1]
        sign = -1 if sum(t) % 2 == 0 else 1            # - (-1)^{|t|}
        for (m, w), coef in _reflect(s[:j]):
            for x, n in _stuffle(w, v):
                tgt = res.setdefault((m, x), {})
                for zw, c in coef.items():
                    _add_into(tgt, zw, _gscale(c, sign * n))
    return tuple(((key, c) for key, c in res.items() if c))


def _to_minus_u(raw):
    """eta(-u + I, w) = sum_l (-1)^l (-u)^(-(w_{r-l+1}+...+w_r)) eta(-u, w_1..w_{r-l})."""
    out: dict = {}
    for (m, w), coef in raw:
        r = len(w)
        for l in range(r + 1):
            a = sum(w[r - l:])
            sgn = (-1) ** l * (-1) ** a
            key = (m, w[:r - l], a)
            tgt = out.setdefault(key, {})
            for zw, c in coef.items():
                _add_into(tgt, zw, _gscale(c, sgn))
    return tuple((k, c) for k, c in out.items() if c)


@lru_cache(maxsize=None)
def _raw(word: tuple, form: str):
    if form == "minus_u_plus_i":
        return tuple(((m, w, 0), c) for (m, w), c in _reflect(word))
    if form == "minus_u":
        return _to_minus_u(_reflect(word))
    raise ValueError(f"unknown form {form!r}: use 'minus_u' or 'minus_u_plus_i'")


def eta_reflect_raw(word, form: str = "minus_u"):
    """Unreduced result: tuple of ((k, w, a), {zeta word: (re, im)}) meaning
    sum c * zeta(word) * per_k(u) * u^(-a) * eta(v, w) with v = -u ("minus_u") or -u + I ("minus_u_plus_i").
    zeta words may start with 1 (stuffle-regularised, zeta(1) = EulerGamma); zeta(()) = 1."""
    w = tuple(int(x) for x in word)
    if any(x < 1 for x in w):
        raise ValueError("eta_reflect: indices must be positive integers")
    return _raw(w, form)


# ---------------------------------------------------------------- regularised MZV -> zeta_reduce

@lru_cache(maxsize=None)
def _zeta_reg(w: tuple):
    """Stuffle regularisation: {(gamma power, convergent word): Fraction}."""
    if not w:
        return {(0, ()): Fraction(1)}
    if w[0] != 1:
        return {(0, w): Fraction(1)}
    if w == (1,):
        return {(1, ()): Fraction(1)}
    a = 0
    while a < len(w) and w[a] == 1:
        a += 1
    rest = w[1:]
    out: dict = {}
    for (g, cw), c in _zeta_reg(rest).items():        # zeta(1) * zeta(rest)
        out[(g + 1, cw)] = out.get((g + 1, cw), 0) + c
    for x, n in _stuffle((1,), rest):
        if x == w:
            continue
        for key, c in _zeta_reg(x).items():
            out[key] = out.get(key, 0) - n * c
    return {k: c / a for k, c in out.items() if c}


_MONO: dict = {}      # monomial key -> Expr (products of Pi, Zeta, MZV and EulerGamma)


@lru_cache(maxsize=None)
def _conv_lin(cw: tuple, even_basis: str):
    """zeta_reduce of a convergent zeta(cw) as {monomial key: Fraction}."""
    from .api import zeta, zeta_reduce
    if not cw:
        _MONO.setdefault((), 1)
        return {(): Fraction(1)}
    r = zeta_reduce(zeta(*cw), even_basis)
    out: dict = {}
    for t in (r.args if r.kind == "add" else [r]):
        fs = t.args if t.kind == "mul" else [t]
        q = Fraction(1)
        rest = []
        for f in fs:
            if f.kind == "number":
                q *= Fraction(f.to_python())
            else:
                rest.append(f)
        key = tuple(sorted(str(f) for f in rest))
        if key not in _MONO:
            m = 1
            for f in rest:
                m = m * f
            _MONO[key] = m
        out[key] = out.get(key, 0) + q
    return out


def _gamma_key(key: tuple, g: int):
    if g == 0:
        return key
    k2 = tuple(sorted(key + (f"EulerGamma^{g}",)))
    if k2 not in _MONO:
        from .api import EulerGamma
        _MONO[k2] = _MONO[key] * EulerGamma ** g
    return k2


def _num(q: Fraction):
    from .api import rational
    return rational(q.numerator, q.denominator)


@lru_cache(maxsize=None)
def _zreg_lin(zw: tuple, even_basis: str):
    """Regularised zeta(zw) as {(gamma power, monomial key): Fraction}. Words 1^a v use
    zeta(1) zeta(1^(a-1) v) = a zeta(1^a v) + (words with fewer leading 1s) directly in the reduced
    monomial space (much smaller than the space of convergent words)."""
    if not zw or zw[0] != 1:
        return {(0, k): q for k, q in _conv_lin(zw, even_basis).items()}
    a = 0
    while a < len(zw) and zw[a] == 1:
        a += 1
    rest = zw[1:]
    out: dict = {}
    for (g, k), q in _zreg_lin(rest, even_basis).items():
        out[(g + 1, k)] = out.get((g + 1, k), 0) + q
    for x, n in _stuffle((1,), rest):
        if x == zw:
            continue
        for key, q in _zreg_lin(x, even_basis).items():
            out[key] = out.get(key, 0) - n * q
    return {k: q / a for k, q in out.items() if q}


@lru_cache(maxsize=None)
def _zlin(zw: tuple, even_basis: str):
    """Regularised zeta(zw) as (denominator, {monomial key: integer numerator})."""
    acc = {_gamma_key(k, g): q for (g, k), q in _zreg_lin(zw, even_basis).items()}
    den = 1
    for v in acc.values():
        den = den * v.denominator // gcd(den, v.denominator)
    return den, tuple((k, int(v * den)) for k, v in acc.items() if v)


def _coef_expr(coef: dict, even_basis: str):
    """sum c_z zeta(z) (Gaussian-integer c_z, regularised words allowed) as a reduced Expr."""
    from .api import I
    lins = [(c, _zlin(zw, even_basis)) for zw, c in coef.items()]
    L = 1
    for _, (den, _) in lins:
        L = L * den // gcd(L, den)
    acc: dict = {}                           # key -> Gaussian integer numerator over L
    for (cr, ci), (den, lin) in lins:
        f = L // den
        ar, ai = cr * f, ci * f
        for key, r in lin:
            old = acc.get(key)
            acc[key] = (ar * r, ai * r) if old is None else (old[0] + ar * r, old[1] + ai * r)
    lin = {k: (Fraction(re, L), Fraction(im, L)) for k, (re, im) in acc.items()}
    total = 0
    for key in sorted(lin):
        re, im = lin[key]
        if re == 0 and im == 0:
            continue
        c = _num(re) + _num(im) * I if im else _num(re)
        total = total + c * _MONO[key]
    return total


# ---------------------------------------------------------------- public API

def per_poly(k: int):
    """Coefficients [c_0..c_k] of p_k with per_k(u) = Pi^k p_k(Coth[Pi u])."""
    p = [Fraction(0), Fraction(1)]
    for n in range(1, k):
        dp = [i * p[i] for i in range(1, len(p))] + [Fraction(0)]     # p'
        q = [Fraction(0)] * (len(dp) + 2)
        for i, c in enumerate(dp):                                     # -(1/n)(1 - x^2) p'
            q[i] -= c / n
            q[i + 2] += c / n
        while len(q) > 1 and q[-1] == 0:
            q.pop()
        p = q
    return p[:k + 1] if k >= 1 else [Fraction(1)]


class EtaReflection:
    """Result of ``eta_reflect``: ``terms`` is a list of (coefficient Expr, k, w, a) meaning
    coefficient * per_k(u) * u^(-a) * eta(v, w), with per_0 = 1 and v = -u (form "minus_u") or -u + I."""

    def __init__(self, word, form, terms, u):
        self.word, self.form, self.terms, self.u = word, form, terms, u

    def __repr__(self):
        return f"EtaReflection(word={self.word}, form={self.form!r}, terms={len(self.terms)})"

    def to_expr(self, periodic: str = "head"):
        """The result as an Expr in eta(v, w) and per_k(u). periodic="head": the inert head
        etaPeriodic(k, u); periodic="explicit": Pi^k p_k(Coth[Pi u])."""
        from . import api
        u = self.u
        v = -u if self.form == "minus_u" else -u + api.I
        head = api.function(PERIODIC_HEAD, 2) if periodic == "head" else None
        total = 0
        for c, k, w, a in self.terms:
            if k == 0:
                pk = 1
            elif head is not None:
                pk = head(k, u)
            else:
                x = api.coth(api.pi * u)
                pk = api.pi ** k * sum(_num(q) * x ** i for i, q in enumerate(per_poly(k)) if q)
            total = total + c * pk * u ** (-a) * (api.eta(v, *w) if w else 1)
        return total


def eta_reflect(word, u=None, form: str = "minus_u", even_basis: str = "pi") -> EtaReflection:
    """Rewrite eta(u, word) (s1 on the largest summation index) through eta words at -u (form="minus_u", with
    powers of 1/u) or at -u + I (form="minus_u_plus_i", no powers of 1/u), the i-periodic monotangents
    per_k(u) = sum_{n in Z} (u + I n)^(-k) (linearly), and MZV coefficients reduced by zeta_reduce."""
    from . import api
    if u is None:
        u = api.symbol("u")
    w = tuple(int(x) for x in word)
    cached = _RESULTS.get((w, form, even_basis))
    if cached is None:
        # The memo tables hold millions of small objects at weight >= 10; cyclic GC passes over them
        # cost up to a second per call and free nothing, so GC is paused during the computation.
        was = gc.isenabled()
        gc.disable()
        try:
            raw = eta_reflect_raw(w, form)
            cached = []
            for (k, ew, a), coef in raw:
                c = _coef_expr(coef, even_basis)
                if c != 0:
                    cached.append((c, k, ew, a))
            cached = tuple(cached)
            _RESULTS[(w, form, even_basis)] = cached
        finally:
            if was:
                gc.enable()
    return EtaReflection(w, form, list(cached), u)


_RESULTS: dict = {}
