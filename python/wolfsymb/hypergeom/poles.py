"""Poles in parameters, regularization, parameter Laurent jets and resonant limits (HG-06; HGE §4.2, §6.1-6.2).

- ``hyper_poles(F, wrt=c)``: the pole structure of a pFq family in one parameter: pole families
  {lower parameter ∈ ℤ≤0} with their generic order, and ``.at(c0)`` classifying a point as Regular,
  Removable, Pole(order) or Unknown by counting, for every coefficient c_n of the series, the zeros of the
  Pochhammer factors at c0 (upper zeros cancel lower ones; an upper parameter fixed at -T truncates the
  series, so lower zeros beyond T do not count). Symbolic other parameters give generic statements with
  explicit conditions (``conditions``); the regularized family is Regular everywhere (entire in the lower
  parameters).
- ``hyper_laurent(F, parameter=c, around=c0, order=k)``: a ``ParameterJet``: the Laurent coefficients of F
  in eps = c - c0 as functions of z, each with an exact closed form where one exists (the residue
  (-1)^K/(K! (K+1)! lambda) prod (a)_{K+1}/prod' (b)_{K+1} X^{K+1} pFq(a+K+1; b'+K+1, K+2; X), the value at a
  regular point, terminating series, Gauss's 2F1(a,b;c;1) jets with Gamma/polygamma/zeta), the exact
  series in X of every coefficient (the coefficients c_n(c0 + eps) are rational in eps: products of linear
  factors expanded as truncated Laurent series), a symbolic general term in n (Gamma form through the
  series engine) and mpmath evaluation (the eps-series of the terms for |X| < 1, a Cauchy integral over
  a circle in the parameter otherwise).
- ``hyper_parameter_limit(F, {c: c0})``: the limit at a parameter point: the value (Regular), the cancelled
  series (Removable), the closed form of a regularized family at a lower pole (DLMF 15.2.3_5/16.2.5 type:
  pFq~(a; b; X) at b_j = -m is prod (a)_{m+1} X^{m+1} pFq~(a+m+1; b'+m+1, m+2; X)); raises ParameterPole for
  an ordinary function at a pole (never replaces it silently by the regularized one).
- Resonant limits (HGE §6.2): with ``at=1`` (2F1 near z = 1, c - a - b -> m ∈ ℤ) or ``at=oo``
  (a - b -> m ∈ ℤ), the connection formula is expanded as a WHOLE: with delta = c - a - b - m (resp.
  b - a - m), every coefficient of the power series in w = 1 - z (resp. y = -1/z) is the sum of the two
  parts' contributions, each a Gamma expression in delta times w^(delta) = exp(delta log w); their Laurent
  expansions in delta are computed by the series engine for a symbolic index K (valid for K >= K0) and for
  the finitely many K < K0, the negative orders are shown to cancel identically (Gamma arguments
  normalised to a canonical representative per integer class), and the delta^0 term is the logarithmic
  formula (DLMF 15.8.10, 15.8.8). ``ResonantLimit.evaluate`` sums it at any precision; naive evaluation
  of the separate parts meets Gamma poles at resonance and catastrophic cancellation near it.
- ``connection_formula(F, at=1)`` is the generic two-term connection formula; at resonance it raises
  ResonanceNeedsLimit (use the resonant limit).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .. import api
from ..api import Expr, number, substitute
from ..errors import ParameterPole, ResonanceNeedsLimit, UnsupportedDomainError
from .declare import Family, as_family, poch
from .system import (Divisor, E, T, as_fraction, depends, free, integer_value, is_numeric, is_zero, mp_eval,
                     poly_coeffs, to_mp)

__all__ = ["hyper_poles", "hyper_laurent", "hyper_parameter_limit", "HyperPoles", "PoleClass",
           "PoleFamily", "ParameterJet", "JetCoefficient", "ResonantLimit", "connection_formula"]


# ---------------------------------------------------------------------------------------------- classification


@dataclass
class PoleClass:
    """The classification of a parameter point: kind in "Regular", "Removable", "Pole", "Unknown";
    ``order`` (Pole); ``conditions`` (Divisors on which the generic statement can fail: e.g. an upper
    parameter reaching a nonpositive integer cancels the pole); ``residue`` the coefficient of
    1/(c - c0) as a Family times a factor (simple poles with a closed form), else None."""

    kind: str
    order: int = 0
    conditions: list = field(default_factory=list)
    note: str = ""
    residue: object = None

    def __repr__(self):
        k = f"Pole({self.order})" if self.kind == "Pole" else self.kind
        c = f", unless {[str(d) for d in self.conditions]}" if self.conditions else ""
        return f"{k}{c}"

    @property
    def is_pole(self) -> bool:
        return self.kind == "Pole"


@dataclass
class PoleFamily:
    """A family of poles {c : locus.expr ∈ ℤ≤0} (a lower parameter at the nonpositive integers), generically
    of order ``order``; ``exceptions`` lists the points where the order drops (terminating upper
    parameters), ``conditions`` the symbolic loci where it can change."""

    parameter: Expr
    locus: Divisor
    order: int
    points: str
    exceptions: list = field(default_factory=list)
    conditions: list = field(default_factory=list)

    def __repr__(self):
        return f"PoleFamily({self.points}, order {self.order})"


@dataclass
class HyperPoles:
    """The pole structure of a family in one parameter (``families``; ``unknown`` lists parameters
    depending nonlinearly on it). ``at(c0)`` classifies a point."""

    family: Family
    parameter: Expr
    families: list
    unknown: list = field(default_factory=list)

    def at(self, c0) -> PoleClass:
        return _classify(self.family, self.parameter, E(c0))

    def has_generic_pole_at(self, c0) -> bool:
        cl = self.at(c0)
        return cl.kind == "Pole"

    def poles(self, kmax: int = 5) -> list:
        """[(c0, PoleClass)] for the first kmax points of every pole family."""
        out = []
        for fam in self.families:
            lam, mu = fam._lin
            for k in range(kmax):
                c0 = T((-k - mu) / lam)
                out.append((c0, self.at(c0)))
        return out

    def __repr__(self):
        if not self.families:
            return f"HyperPoles({self.family} in {self.parameter}: no poles)"
        return f"HyperPoles({self.family} in {self.parameter}: {self.families})"


def _linear(e, c):
    """(lambda, mu) with e = lambda c + mu, or None (nonlinear in c)."""
    e = T(e)
    if not depends(e, c):
        return number(0), e
    num, den = api.fraction(e)
    if depends(den, c):
        return None
    cs = poly_coeffs(num, c)
    if max(cs) != 1:
        return None
    return T(cs.get(1, number(0)) / den), T(cs.get(0, number(0)) / den)


def hyper_poles(F, wrt) -> HyperPoles:
    """The pole structure of F in the parameter ``wrt`` (HGE §6.1): pole families from the lower parameters
    (the ordinary pFq has, generically, simple poles where a lower parameter is a nonpositive integer; the
    regularized pFq~ has none), with exceptions where terminating upper parameters cancel them; points are
    classified by ``.at(c0)`` (Regular / Removable / Pole(order) / Unknown).

        hyper_poles(hyper_family([a, b], [c], z), wrt=c).at(0)      # Pole(1), unless a, b ∈ ℤ≤0 ...
    """
    F = as_family(F)
    c = wrt
    if not F.is_pfq:
        raise UnsupportedDomainError("hyper_poles needs a pFq family")
    fams, unknown = [], []
    if depends(F.argument, c):
        unknown.append(F.argument)
    for x in F.upper + F.lower:
        if _linear(x, c) is None:
            unknown.append(x)
    if not F.regularized:
        lins = {}
        for bj in F.lower:
            lm = _linear(bj, c)
            if lm is None or lm[0] == 0:
                continue
            key = str(T(bj))
            lins.setdefault(key, [bj, lm, 0])
            lins[key][2] += 1
        for key, (bj, (lam, mu), mult) in lins.items():
            conds = []
            for ai in F.upper:
                if not is_numeric(ai):
                    conds.append(Divisor(ai, "nonpositive_integer", "cancels",
                                         "an upper parameter at a nonpositive integer can cancel the pole"))
            exc = []
            T_ = F.terminates()
            if T_ is not None and all(not depends(a, c) for a in F.upper if integer_value(a) == -T_):
                exc.append(f"{api.to_text(bj)} = -k with k >= {T_} (the series terminates at degree {T_})")
            pts = f"{api.to_text(bj)} = 0, -1, -2, ..."
            fam = PoleFamily(c, Divisor(bj, "nonpositive_integer", "lower_pole"), mult, pts, exc, conds)
            fam._lin = (lam, mu)
            fams.append(fam)
    return HyperPoles(F, c, fams, unknown)


def _zero_data(F: Family, c, c0):
    """For each upper/lower parameter at c = c0 + eps: (K or None, slope) where the value is -K (K >= 0
    integer); the conditions for symbolic values."""
    ups, lows, conds = [], [], []
    for x, kind in [(a, "upper") for a in F.upper] + [(b, "lower") for b in F.lower]:
        lm = _linear(x, c)
        v = T(substitute(x, {c: c0}))
        slope = lm[0] if lm is not None else None
        K = integer_value(v)
        entry = (K if (K is not None and K <= 0) else None, slope, v)
        if K is None and not is_numeric(v):
            conds.append(Divisor(v, "nonpositive_integer", "cancels" if kind == "upper" else "extra_pole",
                                 f"generic statement: this {kind} parameter is assumed off ℤ≤0"))
        (ups if kind == "upper" else lows).append(entry)
    return ups, lows, conds


def _classify(F: Family, c, c0) -> PoleClass:
    ups, lows, conds = _zero_data(F, c, c0)
    if any(s is None for _, s, _ in ups + lows) and any(K is not None for K, _, _ in ups + lows):
        return PoleClass("Unknown", conditions=conds, note="a parameter depends nonlinearly on the variable")
    if F.regularized:
        return PoleClass("Regular", conditions=[], note="the regularized family is entire in the parameters")
    trunc = None
    for K, s, _ in ups:
        if K is not None and s == 0:
            trunc = -K if trunc is None else min(trunc, -K)
    for K, s, _ in lows:
        if K is not None and s == 0 and (trunc is None or trunc > -K):
            return PoleClass("Unknown", conditions=conds,
                             note="a lower parameter independent of the variable sits at a pole: the "
                                  "ordinary function is undefined for every value")
    lz = [-K for K, s, _ in lows if K is not None and s != 0]
    uz = [-K for K, s, _ in ups if K is not None and s != 0]
    if not lz:
        return PoleClass("Regular", conditions=conds)
    nmax = max(lz + uz) + 2
    if trunc is not None:
        nmax = min(nmax, trunc + 1)
    best = 0
    zero_over_zero = False
    for n in range(nmax):
        lo = sum(1 for k in lz if k < n)
        up = sum(1 for k in uz if k < n)
        best = max(best, lo - up)
        if lo and up:
            zero_over_zero = True
    if best > 0:
        res = _residue(F, c, c0, ups, lows) if best == 1 else None
        return PoleClass("Pole", best, conds, residue=res)
    if zero_over_zero:
        return PoleClass("Removable", 0, conds, note="the zeros of upper Pochhammer factors cancel the "
                                                     "lower ones (0/0 in the coefficients)")
    return PoleClass("Regular", 0, conds, note="the series terminates before the lower-parameter zeros")


def _residue(F: Family, c, c0, ups, lows):
    """Residue of a simple pole when one lower parameter vanishes there and nothing else does:
    (-1)^K/(K! (K+1)! lambda) prod (a)_{K+1}/prod' (b)_{K+1} X^{K+1} pFq(a+K+1; b'+K+1, K+2; X)."""
    zl = [(j, K, s) for j, (K, s, _) in enumerate(lows) if K is not None and s != 0]
    zu = [K for K, s, _ in ups if K is not None]
    if len(zl) != 1 or zu:
        return None
    j, K, lam = zl[0]
    K = -K
    a0 = [T(substitute(a, {c: c0})) for a in F.upper]
    b0 = [T(substitute(b, {c: c0})) for i, b in enumerate(F.lower) if i != j]
    pre = number((-1) ** K)
    fk = 1
    for i in range(2, K + 1):
        fk *= i
    pre = pre / (fk * fk * (K + 1)) / lam
    for a in a0:
        pre = pre * poch(a, K + 1)
    for b in b0:
        pre = pre / poch(b, K + 1)
    pre = T(pre * F.t0)
    G = Family.pfq([a + K + 1 for a in a0], b0 + [number(K + 2)], F.z, argument=F.argument, n=F.n)
    return _Scaled(T(pre * F.argument ** (K + 1)), G)


@dataclass
class _Scaled:
    """factor * G (a Family); ``expr()`` with the heads when available."""

    factor: Expr
    family: Family

    def expr(self):
        h = self.family.head()
        return None if h is None else T(self.factor) * h

    def numeric(self, values=None, dps=30):
        import mpmath as mp
        with mp.workdps(dps + 10):
            f = to_mp(T(substitute(self.factor, {k: E(v) for k, v in (values or {}).items()})))
            return f * self.family.numeric(values, dps=dps + 10)

    def __repr__(self):
        return f"({api.to_text(self.factor)}) * {self.family}"


# ---------------------------------------------------------------------------------------------- Laurent series arithmetic


class _LSer:
    """A truncated Laurent series sum_{k=0}^{rel-1} c[k] eps^(val + k) (relative precision rel); exact
    (Exprs, together after each step) or numerical (mpmath)."""

    __slots__ = ("val", "c", "exact")

    def __init__(self, val, c, exact):
        self.val, self.c, self.exact = val, c, exact

    def _norm(self, x):
        return T(x) if self.exact else x

    def mul_linear(self, u, w):
        """times (u + w eps)."""
        rel = len(self.c)
        if (is_zero(u) if self.exact else u == 0):
            return _LSer(self.val + 1, [self._norm(w * x) for x in self.c], self.exact)
        out = [self._norm(u * self.c[k] + (w * self.c[k - 1] if k else 0)) for k in range(rel)]
        return _LSer(self.val, out, self.exact)

    def div_linear(self, u, w):
        """divided by (u + w eps)."""
        rel = len(self.c)
        if (is_zero(u) if self.exact else u == 0):
            return _LSer(self.val - 1, [self._norm(x / w) for x in self.c], self.exact)
        r = -w / u
        out = []
        for k in range(rel):        # (1/u) sum_j r^j c[k - j]
            acc = 0
            rp = 1
            for j in range(k + 1):
                acc = acc + rp * self.c[k - j]
                rp = rp * r
            out.append(self._norm(acc / u))
        return _LSer(self.val, out, self.exact)

    def scale(self, s):
        return _LSer(self.val, [self._norm(s * x) for x in self.c], self.exact)

    def coefficient(self, j):
        k = j - self.val
        if 0 <= k < len(self.c):
            return self.c[k]
        if k < 0:
            return number(0) if self.exact else 0
        raise ValueError("beyond the relative precision")


def _param_lin(F: Family, c, c0):
    """[(u_i, w_i)] for the upper and lower parameters: value u and slope w at c = c0 + eps."""
    ups, lows = [], []
    for x in F.upper:
        lm = _linear(x, c)
        if lm is None:
            raise UnsupportedDomainError("Laurent jets need parameters linear in the expansion parameter")
        ups.append((T(substitute(x, {c: c0})), lm[0]))
    for x in F.lower:
        lm = _linear(x, c)
        if lm is None:
            raise UnsupportedDomainError("Laurent jets need parameters linear in the expansion parameter")
        lows.append((T(substitute(x, {c: c0})), lm[0]))
    return ups, lows


def _term_series(F: Family, c, c0, rel, exact, values=None, eps_sym=None):
    """Generator of (n, _LSer of c_n(c0 + eps)) for n = 0, 1, ... (stops after a terminating term)."""
    import mpmath as mp
    ups, lows = _param_lin(F, c, c0)
    if values:
        vals = {k: E(v) for k, v in values.items()}
        ups = [(T(substitute(u, vals)), T(substitute(w, vals))) for u, w in ups]
        lows = [(T(substitute(u, vals)), T(substitute(w, vals))) for u, w in lows]
    if not exact:
        ups = [(to_mp(u), to_mp(w)) for u, w in ups]
        lows = [(to_mp(u), to_mp(w)) for u, w in lows]
    zero = number(0) if exact else mp.mpf(0)
    one = number(1) if exact else mp.mpf(1)
    t0 = T(substitute(F.t0, {c: c0}))
    if values:
        t0 = T(substitute(t0, {k: E(v) for k, v in values.items()}))
    s = _LSer(0, [one] + [zero] * (rel - 1), exact)
    if depends(F.t0, c):
        raise UnsupportedDomainError("a prefactor depending on the expansion parameter")
    s = s.scale(t0 if exact else to_mp(t0))
    if F.regularized:
        # times prod 1/Gamma(b + w eps): Taylor coefficients of rgamma (extra terms: a zero of 1/Γ at a
        # lower pole lowers the relative precision by one, restored by stripping the leading zero)
        relx = rel + len(lows)
        s = _LSer(0, s.c + [zero] * (relx - rel), exact)
        for u, w in lows:
            if exact:
                e = api.symbol("hgeps") if eps_sym is None else eps_sym
                ser = api.series(1 / api.gamma(u + w * e), e, 0, relx)
                cs = [T(ser.coefficient(k)) for k in range(relx)]
            else:
                tay = mp.taylor(mp.rgamma, u, relx - 1)
                cs = [tay[k] * w ** k for k in range(relx)]
            s = _mul_series(s, _LSer(0, cs, exact))
        while len(s.c) > rel and (is_zero(s.c[0]) if exact else s.c[0] == 0):
            s = _LSer(s.val + 1, s.c[1:], exact)
        s = _LSer(s.val, s.c[:rel], exact)
    n = 0
    while True:
        yield n, s
        # c_{n+1} = c_n * prod (n + u_i + w_i eps) / ((n + 1) prod (n + v_j + y_j eps))
        dead = False
        for u, w in ups:
            if (is_zero(n + u) if exact else n + u == 0) and (is_zero(w) if exact else w == 0):
                dead = True
                break
            s = s.mul_linear(n + u, w)
        if dead:
            return
        for u, w in lows:
            if F.regularized:
                s = s.div_linear(n + u, w) if not (is_zero(n + u) if exact else n + u == 0) or not (is_zero(w) if exact else w == 0) else None
                if s is None:
                    # 1/Gamma(b + n + 1) = 1/Gamma(b + n) / (b + n): at b + n = 0 with no slope the
                    # coefficient restarts from 1/Gamma(1) — recompute directly
                    raise UnsupportedDomainError("regularized family with a fixed lower parameter at a pole")
            else:
                s = s.div_linear(n + u, w)
        s = s.scale(one / (n + 1)) if not exact else s.scale(api.rational(1, n + 1))
        n += 1


def _mul_series(a: _LSer, b: _LSer) -> _LSer:
    rel = len(a.c)
    out = []
    for k in range(rel):
        acc = 0
        for j in range(k + 1):
            if j < len(a.c) and k - j < len(b.c):
                acc = acc + a.c[j] * b.c[k - j]
        out.append(T(acc) if a.exact else acc)
    return _LSer(a.val + b.val, out, a.exact)


# ---------------------------------------------------------------------------------------------- jets


@dataclass
class JetCoefficient:
    """The coefficient of eps^j in the parameter jet, a function of z: ``closed_form`` (an Expr, or a
    _Scaled family / Family stand-in while the heads are missing; None when no closed form is known),
    ``general_term`` (the coefficient of X^n as a symbolic expression in ``n``, valid for n >= ``n0``)."""

    j: int
    jet: "ParameterJet"
    closed_form: object = None
    general_term: Expr | None = None
    n0: int = 0

    def series(self, N: int = 8) -> Expr:
        """The exact power series of this coefficient in X up to X^(N-1) (an expression in z)."""
        return self.jet._exact_series(self.j, N)

    def evaluate(self, values=None, z=None, dps: int = 30):
        return self.jet.evaluate(values, z, dps)[self.j]

    def __repr__(self):
        cf = self.closed_form
        if isinstance(cf, Expr):
            cf = api.to_text(cf)
        return f"JetCoefficient(eps^{self.j}: {cf if cf is not None else '<series>'})"


class ParameterJet:
    """The Laurent jet of F in eps = parameter - center up to eps^order: ``coefficients[j]``
    (JetCoefficient) for j = -pole_order .. order; ``classification`` (PoleClass)."""

    def __init__(self, family, parameter, center, order, classification, pole_order, eps):
        self.family, self.parameter, self.center = family, parameter, center
        self.order, self.classification, self.pole_order = order, classification, pole_order
        self.eps = eps
        self.coefficients = {}
        self._gauss = None

    @property
    def valuation(self) -> int:
        return -self.pole_order

    def __getitem__(self, j):
        return self.coefficients[j]

    def principal_part(self):
        return {j: c for j, c in self.coefficients.items() if j < 0}

    def _exact_series(self, j, N):
        if self._gauss is not None:
            return self.coefficients[j].closed_form
        F, c, c0 = self.family, self.parameter, self.center
        rel = self.order + self.pole_order + 1
        out = number(0)
        X = F.argument
        for n, s in _term_series(F, c, c0, rel, True):
            if n >= N:
                break
            out = out + s.coefficient(j) * X ** n
        return out

    def truncate(self) -> Expr:
        """sum eps^j closed_form_j as an expression (needs closed forms as expressions)."""
        out = number(0)
        for j, cf in self.coefficients.items():
            v = cf.closed_form
            if isinstance(v, _Scaled):
                v = v.expr()
            if not isinstance(v, Expr):
                raise UnsupportedDomainError(f"no closed form for the eps^{j} coefficient (use .series(N) or "
                                             ".evaluate)")
            out = out + v * self.eps ** j
        return out

    def evaluate(self, values=None, z=None, dps: int = 30) -> dict:
        """{j: mpmath value of the eps^j coefficient} at parameter values and z: summing the eps-series of
        the terms for |X| < 1 or terminating series; otherwise a Cauchy integral over |eps| = rho with
        F evaluated by mpmath at complex parameters (non-certified: trust numerically_crosschecked)."""
        import mpmath as mp
        F = self.family
        vals = {k: E(v) for k, v in (values or {}).items()}
        if z is not None:
            vals[F.z] = E(z)
        if self._gauss is not None:
            out = {}
            with mp.workdps(dps + 10):
                for j, cf in self.coefficients.items():
                    e = T(substitute(cf.closed_form, vals))
                    out[j] = +mp_eval(e) if not free(e) else None
            return out
        with mp.workdps(dps + 15):
            X = to_mp(T(substitute(F.argument, vals)))
            entire = F.is_pfq and F.p <= F.q and abs(X) <= 50       # convergent everywhere
            if abs(X) < mp.mpf(0.9) or F.terminates() is not None or entire:
                return self._eval_series(vals, X, dps)
            return self._eval_cauchy(vals, dps)

    def _eval_series(self, vals, X, dps):
        import mpmath as mp
        F, c, c0 = self.family, self.parameter, self.center
        rel = self.order + self.pole_order + 1
        js = list(range(-self.pole_order, self.order + 1))
        acc = {j: mp.mpf(0) for j in js}
        eps = mp.mpf(10) ** (-dps - 8)
        small = 0
        pv = {k: v for k, v in vals.items() if k != F.z}
        Xn = mp.mpf(1)
        for n, s in _term_series(F, c, c0, rel, False, values=pv):
            mx = 0
            for j in js:
                t = s.coefficient(j) * Xn
                acc[j] += t
                mx = max(mx, abs(t))
            Xn *= X
            ref = max(abs(v) for v in acc.values()) or 1
            if n > 3 and mx <= eps * ref:
                small += 1
                if small > 3:
                    break
            else:
                small = 0
            if n > 200000:
                raise UnsupportedDomainError("the parameter jet series converges too slowly here")
        return {j: +acc[j] for j in js}

    def _eval_cauchy(self, vals, dps):
        """c_j = (1/M) sum_k F(c0 + rho e^(i th_k)) (rho e^(i th_k))^(-j), doubling M until stable."""
        import mpmath as mp
        from .declare import _mp_pfq
        F, c, c0 = self.family, self.parameter, self.center
        pv = {k: v for k, v in vals.items() if k != F.z}
        env0 = {str(k): to_mp(v) for k, v in pv.items()}
        lams = []
        for x in F.upper + F.lower:
            lm = _linear(x, c)
            if lm is not None and lm[0] != 0:
                lams.append(abs(mp_eval(lm[0], env0)))
        rho = mp.mpf(1) / (4 * max(lams + [mp.mpf(1)]))
        Xv = to_mp(T(substitute(F.argument, vals)))
        t0 = mp_eval(T(substitute(F.t0, pv)), env0)
        c0v = mp_eval(c0, env0)
        js = list(range(-self.pole_order, self.order + 1))

        def at(M):
            pts = []
            for k in range(M):
                e = rho * mp.expj(2 * mp.pi * k / M)
                env = dict(env0)
                env[str(c)] = c0v + e
                up = [mp_eval(x, env) for x in F.upper]
                lo = [mp_eval(x, env) for x in F.lower]
                pts.append((e, t0 * _mp_pfq(up, lo, Xv, F.regularized)))
            return {j: mp.fsum(v * e ** (-j) for e, v in pts) / M for j in js}

        M = 16
        prev = at(M)
        while True:
            M *= 2
            cur = at(M)
            err = max(abs(cur[j] - prev[j]) for j in js)
            scale = max(abs(cur[j]) for j in js) or 1
            if err <= mp.mpf(10) ** (-dps - 5) * scale or M >= 4096:
                return cur
            prev = cur


def hyper_laurent(F, parameter, around, order: int = 2) -> ParameterJet:
    """The parameter Laurent jet of F in eps = parameter - around up to eps^order (HGE §6.1, §6.3).

    Each coefficient (a function of z) comes with its exact power series in X (``.series(N)``), a closed
    form when one is known (residue at a simple pole, the value at a regular point, terminating series,
    Gauss's 2F1(a, b; c; 1) with Gamma/polygamma/zeta jets) and mpmath evaluation (``evaluate``).

        jet = hyper_laurent(hyper_family([a, b], [c], z), parameter=c, around=0, order=1)
        jet.pole_order, jet[-1].closed_form        # 1, a b z 2F1(a+1, b+1; 2; z)
    """
    F = as_family(F)
    c = parameter
    c0 = E(around)
    eps = api.symbol("eps" if "eps" not in {str(s) for s in F.parameters} else "hgeps")
    cl = _classify(F, c, c0) if F.is_pfq else PoleClass("Unknown")
    # Gauss's sum at X = 1 (2F1): exact jets of the Gamma quotient
    if F.is_pfq and F.p == 2 and F.q == 1 and is_zero(F.argument - 1) and not F.regularized:
        return _gauss_jet(F, c, c0, order, eps)
    if cl.kind == "Unknown" and cl.note.startswith("a lower parameter independent"):
        raise ParameterPole(f"{F} is undefined for every value of {c}: {cl.note}")
    m = cl.order if cl.kind == "Pole" else 0
    if cl.kind == "Unknown":
        ups, lows = _param_lin(F, c, c0)
        m = sum(1 for u, w in lows if integer_value(u) is not None and integer_value(u) <= 0 and w != 0)
    jet = ParameterJet(F, c, c0, order, cl, m, eps)
    term = F.terminates()
    fixed_term = term is not None and all(not depends(a, c) for a in F.upper if integer_value(a) == -term)
    for j in range(-m, order + 1):
        jc = JetCoefficient(j, jet)
        if fixed_term:
            jc.closed_form = jet._exact_series(j, term + 1)
        elif j == -1 and m == 1 and cl.residue is not None:
            r = cl.residue
            jc.closed_form = r.expr() if r.expr() is not None else r
        elif j == 0 and m == 0 and cl.kind == "Regular":
            G = F.substitute({c: c0})
            jc.closed_form = G.head() if G.head() is not None else G
        jc.general_term, jc.n0 = _general_term(F, c, c0, j, m)
        jet.coefficients[j] = jc
    return jet


def _general_term(F: Family, c, c0, j, m):
    """The coefficient of eps^j in c_n(c0 + eps) for symbolic n (Gamma form, the series engine): valid for
    n beyond every zero index."""
    try:
        e = api.symbol("hgeps")
        n = api.symbol("n") if "n" not in {str(s) for s in F.parameters} else api.symbol("hgn")
        expr = F.t0
        sub = {c: c0 + e}
        for a in F.upper:
            a = substitute(a, sub)
            expr = expr * api.gamma(a + n) / api.gamma(a)
        for b in F.lower:
            b = substitute(b, sub)
            expr = expr / api.gamma(b + n) * (1 if F.regularized else api.gamma(b))
        expr = expr / api.gamma(n + 1)
        s = api.series(expr, e, 0, j + 1)
        g = T(s.coefficient(j))
        ups, lows, _ = _zero_data(F, c, c0)
        ks = [-K for K, _, _ in ups + lows if K is not None]
        return g, (max(ks) + 1 if ks else 0)
    except Exception:  # noqa: BLE001
        return None, 0


def _gauss_jet(F, c, c0, order, eps):
    """Jets of 2F1(a, b; c; 1) = Γ(c)Γ(c-a-b)/(Γ(c-a)Γ(c-b)) (Re(c - a - b) > 0 at the center)."""
    a, b = F.upper
    cc = F.lower[0]
    sub = {c: c0 + eps}
    a1, b1, c1 = (T(substitute(x, sub)) for x in (a, b, cc))
    s0 = T(substitute(cc - a - b, {c: c0}))
    if is_numeric(s0):
        v = to_mp(s0)
        import mpmath as mp
        if mp.re(v) <= 0:
            raise ParameterPole(f"2F1 at z = 1 diverges for Re(c - a - b) <= 0 (here c - a - b = {api.to_text(s0)}); "
                                "the Gauss quotient is not its value", data={"c-a-b": api.to_text(s0)},
                                hint="expand around z = 1 with hyper_parameter_limit(..., at=1)")
    g = api.gamma(c1) * api.gamma(c1 - a1 - b1) / (api.gamma(c1 - a1) * api.gamma(c1 - b1)) * \
        T(substitute(F.t0, sub))
    ser = api.series(g, eps, 0, order + 1)
    val = ser.valuation
    try:
        val = int(val)
    except Exception:  # noqa: BLE001
        val = 0
    m = max(0, -val)
    cl = PoleClass("Pole", m) if m else PoleClass("Regular")
    jet = ParameterJet(F, c, c0, order, cl, m, eps)
    jet._gauss = ser
    for j in range(-m, order + 1):
        jet.coefficients[j] = JetCoefficient(j, jet, T(ser.coefficient(j)))
    return jet


# ---------------------------------------------------------------------------------------------- limits


@dataclass
class ParameterLimit:
    """The limit of F at a parameter point: ``value`` (an Expr or Family stand-in), ``kind`` (the
    classification there), ``exact`` (closed form) and ``jet`` (the ParameterJet used for removable
    points; its eps^0 coefficient is the limit)."""

    family: Family
    point: dict
    value: object
    kind: str
    exact: bool = True
    jet: ParameterJet | None = None
    note: str = ""

    def series(self, N: int = 8):
        if self.jet is not None:
            return self.jet[0].series(N)
        v = self.value
        return v.series(N) if isinstance(v, Family) else v

    def numeric(self, values=None, z=None, dps: int = 30):
        import mpmath as mp
        if self.jet is not None:
            return self.jet.evaluate(values, z, dps)[0]
        v = self.value
        vals = dict(values or {})
        if isinstance(v, Family):
            if z is not None:
                vals[v.z] = z
            return v.numeric(vals, dps=dps)
        if isinstance(v, _Scaled):
            if z is not None:
                vals[v.family.z] = z
            return v.numeric(vals, dps)
        if z is not None:
            vals[self.family.z] = z
        with mp.workdps(dps + 10):
            return mp_eval(T(substitute(v, {k: E(x) for k, x in vals.items()})))

    def __repr__(self):
        return f"ParameterLimit({self.kind}: {self.value})"


def hyper_parameter_limit(F, values=None, *, constraint=None, value=None, at=None, order: int = 0,
                          approach: str = "analytic", branch: str = "principal"):
    """The limit of F as parameters approach ``values`` ({parameter: value}).

    - Regular point: the function there; Removable: the cancelled series (a ParameterLimit with the jet);
      a regularized family at a lower-parameter pole: the closed form prod (a)_{m+1} X^{m+1}
      pFq~(a+m+1; b'+m+1, m+2; X); an ordinary function at a pole raises ParameterPole (with the order and
      the residue in ``data``) — never silently replaced by the regularized family (HGE §12.2).
    - ``at=1`` / ``at=oo`` (2F1): the resonant limit of the connection formula at z = 1 (c - a - b -> m) or
      z = oo (a - b -> m), expanded as a whole (a ResonantLimit; ``order`` > 0 also gives the higher
      coefficients in delta). ``constraint=c - a - b, value=m`` is the same request in HGE §12.2's form.
    """
    F = as_family(F)
    if branch != "principal":
        raise UnsupportedDomainError("only the principal branch is implemented here (continuation: hyper_continue)")
    if approach != "analytic":
        raise UnsupportedDomainError("approach must be 'analytic' (the limit of the analytic continuation in the "
                                     "parameters)")
    if constraint is not None:
        if not (F.is_pfq and F.p == 2 and F.q == 1):
            raise UnsupportedDomainError("constraint limits are implemented for 2F1")
        a, b = F.upper
        c = F.lower[0]
        m = integer_value(value)
        if m is None:
            raise ValueError("value must be an integer (a resonant locus)")
        if is_zero(T(constraint) - (c - a - b)):
            return _resonant_2f1(F, 1, m, order, values)
        if is_zero(T(constraint) - (b - a)):
            return _resonant_2f1(F, api.oo, m, order, values)
        if is_zero(T(constraint) - (a - b)):
            return _resonant_2f1(F.with_parameters([b, a]), api.oo, m, order, values)
        raise UnsupportedDomainError("constraint must be c - a - b (at z = 1) or a - b (at z = oo)")
    vals = {k: E(v) for k, v in (values or {}).items()}
    if at is not None:
        if not (F.is_pfq and F.p == 2 and F.q == 1):
            raise UnsupportedDomainError("resonant limits are implemented for 2F1")
        G = F.substitute(vals) if vals else F
        a, b = G.upper
        c = G.lower[0]
        if str(at) in ("1",):
            m = integer_value(T(c - a - b))
            if m is None:
                raise UnsupportedDomainError("c - a - b is not an integer here: the generic connection "
                                             "formula applies (poles.connection_formula)")
            return _resonant_2f1(G, 1, m, order, None, resonant_family=True)
        if str(at) in ("oo", "infinity"):
            m = integer_value(T(b - a))
            if m is None:
                m2 = integer_value(T(a - b))
                if m2 is None:
                    raise UnsupportedDomainError("a - b is not an integer here: the generic formula applies")
                G = G.with_parameters([b, a])
                m = m2
            if m < 0:
                G = G.with_parameters([G.upper[1], G.upper[0]])
                m = -m
            return _resonant_2f1(G, api.oo, m, order, None, resonant_family=True)
        raise ValueError("at must be 1 or oo")
    if not vals:
        raise ValueError("give the parameter values")
    if len(vals) != 1:
        # several parameters: approach along a line c_i = v_i + t (the classification is per line)
        G = F
        for k, v in vals.items():
            G = hyper_parameter_limit(G, {k: v}).value
            if not isinstance(G, Family):
                break
        return ParameterLimit(F, vals, G, "Regular")
    (c, c0), = vals.items()
    cl = _classify(F, c, c0)
    if cl.kind == "Regular":
        G = F.substitute(vals)
        if F.regularized:
            G = _regularized_at_pole(G)
        return ParameterLimit(F, vals, G.head() if G.head() is not None and isinstance(G, Family) else G, "Regular")
    if cl.kind == "Pole":
        res = cl.residue
        raise ParameterPole(
            f"{F} has a pole of order {cl.order} at {api.to_text(c)} = {api.to_text(c0)}",
            data={"order": cl.order, "residue": repr(res) if res is not None else None,
                  "conditions": [str(d) for d in cl.conditions]},
            hint="use the regularized family (regularized=True) or hyper_laurent for the Laurent jet")
    if cl.kind == "Removable":
        jet = hyper_laurent(F, c, c0, order=0)
        return ParameterLimit(F, vals, jet[0].closed_form if jet[0].closed_form is not None else jet[0], "Removable",
                              exact=jet[0].closed_form is not None, jet=jet)
    raise UnsupportedDomainError(f"the limit is not decided here: {cl.note}")


def _regularized_at_pole(G: Family):
    """pFq~ with a lower parameter at -m rewritten as prod (a)_{m+1} X^{m+1} pFq~(a+m+1; b'+m+1, m+2; X)
    (recursively); unchanged when no lower parameter is a nonpositive integer."""
    for j, b in enumerate(G.lower):
        k = integer_value(b)
        if k is not None and k <= 0:
            m = -k
            pre = G.t0
            for a in G.upper:
                pre = pre * poch(a, m + 1)
            pre = T(pre)
            if pre == 0:
                return Family.pfq([], [], G.z, argument=G.argument, t0=0)
            up = [a + m + 1 for a in G.upper]
            lo = [bb + m + 1 for i, bb in enumerate(G.lower) if i != j] + [number(m + 2)]
            H = Family.pfq(up, lo, G.z, argument=G.argument, regularized=True,
                           t0=T(pre * G.argument ** (m + 1)), n=G.n)
            return _regularized_at_pole(H)
    return G


# ---------------------------------------------------------------------------------------------- resonance


def connection_formula(F, at=1):
    """The generic two-term connection formula of 2F1 at z = 1 (DLMF 15.8.4 / 15.10.21) as a list of
    (coefficient, power, Family) with F = sum coefficient * power * Family; raises ResonanceNeedsLimit
    when c - a - b is an integer (the coefficients are individually singular)."""
    F = as_family(F)
    if not (F.is_pfq and F.p == 2 and F.q == 1) or str(at) != "1":
        raise UnsupportedDomainError("connection_formula implements 2F1 at z = 1")
    a, b = F.upper
    c = F.lower[0]
    s = T(c - a - b)
    if integer_value(s) is not None:
        raise ResonanceNeedsLimit(f"c - a - b = {api.to_text(s)} is an integer: the connection coefficients "
                                  "are individually singular", data={"c-a-b": api.to_text(s)},
                                  hint="hyper_parameter_limit(F, at=1) expands the whole formula")
    w = T(1 - F.argument)
    G = api.gamma
    A = G(c) * G(c - a - b) / (G(c - a) * G(c - b))
    B = G(c) * G(a + b - c) / (G(a) * G(b))
    F1 = Family.pfq([a, b], [a + b - c + 1], F.z, argument=w)
    F2 = Family.pfq([c - a, c - b], [c - a - b + 1], F.z, argument=w)
    return [(T(A * F.t0), number(1), F1), (T(B * F.t0), w ** (c - a - b), F2)]


def _split_int(x):
    """(base, offset) with x = base + offset, offset the integer part of the expanded sum."""
    x = api.expand(E(x))
    parts = list(x.args) if x.kind == "add" else [x]
    off = 0
    rest = []
    for p in parts:
        f = as_fraction(p)
        if f is not None and f.denominator == 1:
            off += int(f)
        else:
            rest.append(p)
    return T(sum(rest, number(0))), off


def _gnorm(expr, K=None):
    """Rewrite Gamma(s + i), polygamma(r, s + i) and (-1)^(s + i) (i integer) through the representative
    with the smallest integer offset in each class s, so identities among Gamma quotients with
    integer-shifted arguments reduce to rational identities (``together``)."""
    calls = []

    def walk(e):
        if e.kind == "call" and e.name in ("Gamma", "polygamma") and not (e.name == "Gamma" and len(e.args) != 1):
            calls.append(e)
        if e.kind == "pow" and e.args[0] == -1:
            calls.append(e)
        if e.kind not in ("number", "symbol", "constant"):
            for x in e.args:
                walk(x)

    walk(E(expr))
    classes = {}
    for e in calls:
        arg = e.args[-1] if e.kind == "call" else e.args[1]
        if is_numeric(arg):
            # numerical rational arguments: Gamma(-7/6) and Gamma(-1/6) are in the same class (the
            # resonant limit at oo with numerical parameters needs Gamma(-1/6) = -7/6 Gamma(-7/6) for the
            # negative delta-orders to cancel); integers and other numbers are left alone
            f = as_fraction(arg)
            if e.kind == "pow" or f is None or f.denominator == 1:
                continue
            fl = f.numerator // f.denominator
            base, off = api.rational((f - fl).numerator, (f - fl).denominator), int(fl)
            classes.setdefault((False, "#" + str(base)), [base, set()])[1].add(off)
            continue
        base, off = _split_int(arg)
        classes.setdefault((e.kind == "pow", str(base)), [base, set()])[1].add(off)
    sub = {}
    for (is_sign, _), (base, offs) in classes.items():
        m0 = min(offs)
        x0 = base + m0
        for o in offs:
            d = o - m0
            x = base + o
            if is_sign:
                sub[number(-1) ** x] = number(-1) ** x0 * (-1) ** d
                continue
            sub[api.gamma(x)] = api.gamma(x0) * poch(x0, d)
            for r in range(0, 4):
                acc = api.polygamma(r, x0)
                for i in range(d):
                    acc = acc + (-1) ** r * _fact(r) / (x0 + i) ** (r + 1)
                sub[api.polygamma(r, x)] = acc
    out = E(expr)
    for old, new in sub.items():
        if old != new:
            out = api.replace(out, old, new)
    return T(out)


def _fact(r):
    f = 1
    for i in range(2, r + 1):
        f *= i
    return f


@dataclass
class ResonantLimit:
    """A resonant 2F1 expanded as a whole (HGE §6.2): F = prefactor * sum_K T_K y^K with y = 1 - z (at=1)
    or -1/z (at=oo), T_K = sum_j delta^j T_{K,j}; T_{K,j} contains the logarithm ``log`` (log(1 - z) or
    -log(-z) on the principal branch). ``general[j]`` is T_{K,j} for symbolic ``K`` >= ``K0``, ``low[K][j]``
    the finitely many others; ``cancelled_orders`` the negative delta-orders shown to vanish identically
    (``has_valid_combined_laurent_expansion``)."""

    family: Family
    at: object
    m: int
    delta: Expr
    K: Expr
    y: Expr
    log: Expr
    logsym: Expr
    prefactor: Expr
    K0: int
    Kmin: int
    general: dict
    low: dict
    cancelled_orders: list
    order: int
    resonant_family: bool = True
    part_pole_orders: list = field(default_factory=list)

    @property
    def has_valid_combined_laurent_expansion(self) -> bool:
        return all(self.cancelled_orders) if self.cancelled_orders else True

    def term(self, K: int, j: int = 0) -> Expr:
        """T_{K,j} with the logarithm written out."""
        if K < self.Kmin:
            return number(0)
        e = self.low[K][j] if K < self.K0 else substitute(self.general[j], {self.K: K})
        return T(substitute(e, {self.logsym: self.log}))

    def expr(self, N: int = 6, j: int = 0) -> Expr:
        """prefactor * sum_{K < N} T_{K,j} y^K (the truncated logarithmic expansion)."""
        out = number(0)
        for K in range(self.Kmin, N):
            out = out + self.term(K, j) * self.y ** K
        return self.prefactor * out

    def evaluate(self, z=None, values=None, dps: int = 30, j: int = 0):
        """The value at z (mpmath, summing until the terms are below 10^-dps; |y| < 1)."""
        import mpmath as mp
        vals = {k: E(v) for k, v in (values or {}).items()}
        F = self.family
        with mp.workdps(dps + 20):
            env = {str(k): to_mp(v) for k, v in vals.items()}
            zv = to_mp(E(z)) if not isinstance(z, (mp.mpf, mp.mpc)) else z
            env[str(F.z)] = zv
            yv = mp_eval(self.y, env)
            if abs(yv) >= 1:
                raise UnsupportedDomainError("the resonant expansion converges for |y| < 1")
            Lv = mp_eval(self.log, env)
            env[str(self.logsym)] = Lv
            pre = mp_eval(self.prefactor, env)
            total = mp.mpf(0)
            gen = T(substitute(self.general[j], vals)) if vals else self.general[j]
            K = self.Kmin
            small = 0
            tol = mp.mpf(10) ** (-dps - 15)
            while True:
                if K < self.K0:
                    t = mp_eval(T(substitute(self.low[K][j], vals)) if vals else self.low[K][j], env)
                else:
                    env[str(self.K)] = mp.mpf(K)
                    t = mp_eval(gen, env)
                t = t * yv ** K
                total += t
                if K > self.K0 + 2 and abs(t) <= tol * max(abs(total), tol):
                    small += 1
                    if small >= 3:
                        break
                else:
                    small = 0
                K += 1
                if K > 100000:
                    raise UnsupportedDomainError("too many terms")
            return +(pre * total)

    def __repr__(self):
        ok = "valid" if self.has_valid_combined_laurent_expansion else "INVALID"
        return (f"ResonantLimit({self.family} at z = {self.at}, m = {self.m}: combined Laurent expansion "
                f"{ok}; general term for K >= {self.K0})")


def _resonant_2f1(F: Family, at, m: int, order: int, values=None, resonant_family=False):
    """Build the ResonantLimit of 2F1 at z = 1 (c = a + b + m + delta) or z = oo (b = a + m + delta)."""
    a, b = F.upper
    c = F.lower[0]
    d = api.symbol("delta")
    K = api.symbol("K")
    Ls = api.symbol("Lw")
    G = api.gamma
    X = F.argument
    if str(at) == "1":
        # c - a - b = m + delta; the base family's c is replaced
        cd = a + b + m + d
        y = T(1 - X)
        log = api.log(y)
        A = G(cd) * G(m + d) / (G(cd - a) * G(cd - b))
        B = G(cd) * G(-m - d) / (G(a) * G(b))
        # part 1: A * (a)_k (b)_k / ((1 - m - delta)_k k!) y^k            (offset 0)
        # part 2: B * y^(m + delta) (c-a)_k (c-b)_k / ((1 + m + delta)_k k!) y^k   (offset m)
        def p1(k):
            return A * G(a + k) * G(b + k) / (G(a) * G(b)) * G(1 - m - d) / (G(1 - m - d + k) * G(k + 1))

        def p2(k):
            return (B * api.exp(d * Ls) * G(cd - a + k) * G(cd - b + k) / (G(cd - a) * G(cd - b))
                    * G(1 + m + d) / (G(1 + m + d + k) * G(k + 1)))
        parts = [(0, p1), (m, p2)]
        pre = F.t0
        fam = F.with_parameters([a, b], [a + b + m])
    else:
        # b = a + m + delta, m >= 0; (-z)^(-a) prefactor, y = -1/z, Lw = log(y) = -log(-z)
        bd = a + m + d
        y = T(-1 / X)
        log = -api.log(-X)
        A = G(c) * G(bd - a) / (G(bd) * G(c - a))
        B = G(c) * G(a - bd) / (G(a) * G(c - bd))
        # z^(-k) = (-1)^k y^k
        def p1(k):
            return (A * G(a + k) * G(a - c + 1 + k) / (G(a) * G(a - c + 1)) * G(a - bd + 1)
                    / (G(a - bd + 1 + k) * G(k + 1)) * (-1) ** k)

        def p2(k):
            return (B * api.exp(d * Ls) * G(bd + k) * G(bd - c + 1 + k) / (G(bd) * G(bd - c + 1))
                    * G(bd - a + 1) / (G(bd - a + 1 + k) * G(k + 1)) * (-1) ** k)
        parts = [(0, p1), (m, p2)]
        pre = F.t0 * (-X) ** (-a)
        fam = F.with_parameters([a, a + m], [c])
    offs = [s for s, _ in parts]
    K0, Kmin = max(offs), min(offs)
    # general term: all parts with symbolic K
    # each part separately (they are individually singular), then the combination order by order
    sers = [api.series(p(K - s), d, 0, order + 1) for s, p in parts]
    vals_ = [int(sr.valuation) for sr in sers]
    part_poles = [max(0, -v) for v in vals_]
    cancelled = []
    for j in range(min(vals_ + [0]), 0):
        cj = T(sum((sr.coefficient(j) for sr in sers), number(0)))
        cancelled.append(cj == 0 or _gnorm(cj) == 0)
    general = {}
    for j in range(order + 1):
        cj = T(sum((sr.coefficient(j) for sr in sers), number(0)))
        general[j] = _tidy(cj, K)
    low = {}
    for Kn in range(Kmin, K0):
        srs = [api.series(p(number(Kn - s)), d, 0, order + 1) for s, p in parts if Kn - s >= 0]
        for j in range(min([int(x.valuation) for x in srs] + [0]), 0):
            cj = T(sum((x.coefficient(j) for x in srs), number(0)))
            cancelled.append(cj == 0 or _gnorm(cj) == 0)
        low[Kn] = {j: T(sum((x.coefficient(j) for x in srs), number(0))) for j in range(order + 1)}
    out = ResonantLimit(fam, at, m, d, K, y, log, Ls, pre, K0, Kmin, general, low, cancelled, order,
                        resonant_family)
    out.part_pole_orders = part_poles
    return out


def _tidy(e, K=None):
    try:
        g = _gnorm(e)
        return g if api.leaf_count(g) <= api.leaf_count(e) else e
    except Exception:  # noqa: BLE001
        return e
