"""Asymptotic expansions of hypergeometric functions with sectors and remainder bounds (HG-10; HGE-1 §7).

- q+1Fq at z -> oo and z -> 1 (regular singular points): F = sum_j C_j y_j with the canonical Frobenius basis y_j
  at the point (logarithms when exponents differ by integers: resonant a - b at oo, c - a - b at 1) and certified
  connection constants C_j from the path transport (hypergeom.continuation); for 2F1 off resonance the constants
  are also given exactly (DLMF 15.8.2, 15.10.21). These expansions converge (|z| > 1, |1 - z| < 1), so the sector
  is the whole principal sheet and the remainder bound is certified (the kernel's majorant of the tail).
- Kummer U(a, b, z) and M(a, b, z) at z -> oo (irregular singular point): DLMF 13.7.2-13.7.3 with explicit
  sectors, Stokes and anti-Stokes lines; the remainder of U is certified by DLMF 13.7.5 where it applies
  (|ph z| <= pi/2, |z| >= 2 |b - 2a|), otherwise (and for M) the bound is marked heuristic (the first omitted
  terms), never presented as an enclosure.

Branches: expansions at infinity are written with principal powers of (-z) (2F1, |ph(-z)| < pi; on the cut z > 1
the limit from below, Mathematica's convention) or of z (Kummer); at z = 1 with principal powers of (1 - z).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .. import _core, api
from ..api import Expr, I, number, pi
from ..errors import BranchRequired, NoCertifiedMethod, UnsupportedDomainError
from .continuation import (CBall, HyperSpec, LocalBasis, _as_expr, _int_value, _is0, _simp, hyper_connection_matrix,
                           hyper_spec, hyper_system, qqi)

__all__ = ["AsymptoticExpansion", "AsymptoticTerm", "Sector", "RemainderBound", "hyper_asymptotic"]


# ============================================================================================== data


@dataclass
class Sector:
    """Directions theta = ph z (radians) where the expansion holds: lo < theta < hi (closed sub-sectors
    lo + delta <= theta <= hi - delta for Poincare expansions; all directions of the principal sheet for convergent
    ones)."""

    lo: float
    hi: float
    description: str
    convergent: bool = False

    def contains(self, theta: float) -> bool:
        return self.lo < theta < self.hi

    def __repr__(self):
        return f"Sector({self.lo / math.pi:+.3g} pi < ph z < {self.hi / math.pi:+.3g} pi: {self.description})"


@dataclass
class RemainderBound:
    """kind: "certified" (a proved bound, ``at(z)`` gives it), "heuristic" (an estimate: the first omitted
    terms), or None. ``formula`` states which bound is used and where it holds."""

    kind: str | None
    formula: str
    at: object = None                     # callable z -> float (upper bound), or None

    def __repr__(self):
        return f"RemainderBound({self.kind}: {self.formula})"


@dataclass
class AsymptoticTerm:
    """constant * scale * sum_n coefficients[n] * u^n (u the expansion variable, e.g. 1/z), with log powers in
    ``log_series`` for logarithmic Frobenius elements."""

    constant: object                      # Expr (exact) or CBall (certified) or a symbol name
    scale: Expr
    series: list                          # Expr coefficients
    note: str = ""


@dataclass
class AsymptoticExpansion:
    """An asymptotic (or convergent local) expansion with its sector, constants and remainder bound."""

    function: object
    variable: Expr
    limit: object
    direction: float
    terms: int
    formal_series: Expr
    leading: Expr
    sector: Sector
    remainder_bound: RemainderBound
    connection_constants: dict = field(default_factory=dict)
    stokes_lines: list = field(default_factory=list)
    anti_stokes_lines: list = field(default_factory=list)
    validity: list = field(default_factory=list)
    trust: str = "symbolically_certified"
    _evaluator: object = None

    def evaluate(self, z, digits: int = 30):
        """(value, bound): the truncated expansion at a numeric z (mpmath, digits + 15 working digits) and the
        remainder bound there (a float; None when not available). Inspect ``remainder_bound.kind`` before
        treating the pair as an enclosure."""
        if self._evaluator is None:
            raise UnsupportedDomainError("numeric evaluation needs numeric parameters")
        return self._evaluator(z, digits)

    def explain(self) -> str:
        lines = [f"{self.function} as {self.variable} -> {self.limit} (direction {self.direction:g}), "
                 f"{self.terms} terms",
                 f"sector: {self.sector}",
                 f"remainder: {self.remainder_bound}"]
        if self.stokes_lines:
            lines.append("Stokes lines: " + ", ".join(f"ph z = {s / math.pi:g} pi" for s in self.stokes_lines))
        if self.anti_stokes_lines:
            lines.append("anti-Stokes lines: " + ", ".join(f"ph z = {s / math.pi:g} pi" for s in self.anti_stokes_lines))
        for k, v in self.connection_constants.items():
            lines.append(f"{k} = {v.get('exact', '')} {v.get('ball', '')} ({v.get('status', '')})")
        lines.extend(self.validity)
        return "\n".join(lines)

    def __repr__(self):
        return f"AsymptoticExpansion({self.formal_series} + ..., {self.sector!r}, {self.remainder_bound!r})"


# ============================================================================================== helpers


def _poch(x, n: int) -> Expr:
    e = number(1)
    for k in range(n):
        e = e * (_as_expr(x) + k)
    return _simp(e)


def _numeric(e) -> bool:
    return not _core.free_symbols(_as_expr(e))


def _mp(e, dps):
    import mpmath
    q = qqi(e)
    if q is not None:
        with mpmath.workdps(dps):
            return mpmath.mpc(mpmath.mpf(q.re.numerator) / q.re.denominator, mpmath.mpf(q.im.numerator) / q.im.denominator)
    b = api.evaluate(_as_expr(e), backend="arb", digits=dps)
    with mpmath.workdps(dps):
        return mpmath.mpc(mpmath.mpf(b.real), mpmath.mpf(b.imag))


def _exact_frobenius(basis: LocalBasis, nterms: int) -> list:
    """Exact coefficients u[e][n][l] of the canonical Frobenius basis (the kernel's recurrence in exact
    arithmetic): y_e = t^lambda sum_n sum_l u t^n log^l(t)/l!."""
    Q = basis.Q
    J = len(Q) - 1

    def taylor(poly, x, upto):
        out = []
        for p in range(upto):
            acc = number(0)
            for m in range(p, len(poly)):
                acc = acc + poly[m] * math.comb(m, p) * _as_expr(x) ** (m - p)
            out.append(_simp(acc))
        return out

    res = []
    for lead, offs, mults in basis.groups:
        K = sum(mults)
        els = [(i, k) for i in range(len(offs)) for k in range(mults[i])]
        u = [[] for _ in els]
        for n in range(nterms):
            ridx = offs.index(n) if n in offs else -1
            mu = mults[ridx] if ridx >= 0 else 0
            q = taylor(Q[0], _simp(lead + n), K + mu + 1)
            for e, (i, k) in enumerate(els):
                v = [number(0)] * K
                for j in range(1, min(J, n) + 1):
                    up = u[e][n - j]
                    if all(_is0(x) for x in up) or not Q[j]:
                        continue
                    tj = taylor(Q[j], _simp(lead + n - j), K)
                    for l in range(K):
                        for p in range(K - l):
                            v[l] = v[l] - tj[p] * up[l + p]
                un = [number(0)] * K
                for m in range(K - 1, mu - 1, -1):
                    t = v[m - mu]
                    for p in range(1, K - m):
                        t = t - q[mu + p] * un[m + p]
                    un[m] = _simp(t / q[mu])
                for l in range(mu):
                    un[l] = number(1) if (ridx == i and l == k) else number(0)
                u[e].append([_simp(x) for x in un])
        res.extend(u)
    return res


# ============================================================================================== regular singular


def _regular_expansion(spec: HyperSpec, F, var, limit, direction, terms, digits):
    sys_ = hyper_system(spec)
    point = "infinity" if limit == "infinity" else 1
    basis = sys_.local_basis(point)
    cm = hyper_connection_matrix(spec, 0, point, digits=digits)
    idx0 = sys_.analytic_index(sys_.local_basis(0))
    K = cm.matrix.column(idx0)
    scale_name = "(-z)" if point == "infinity" else "(1-z)"
    if point == "infinity":
        tvar = -1 / var
        logt = -api.log(-var)
        def tpow(lam):
            return (-var) ** (-lam)
    else:
        tvar = 1 - var
        logt = api.log(1 - var)
        def tpow(lam):
            return (1 - var) ** lam
    U = _exact_frobenius(basis, terms)
    els = basis.elements
    # the series of an element are relative to its group's leader: y = t^leader sum_n sum_l u t^n log^l / l!
    leaders = [lead for lead, offs, mults in basis.groups for o, m in zip(offs, mults) for _ in range(m)]
    # exact constants for 2F1 off resonance
    exact = [None] * len(els)
    status = "certified numerically by path transport (hypergeom.continuation)"
    if spec.p == 2 and spec.q == 1 and all(m == [1] for _, _, m in basis.groups) and len(basis.groups) == 2:
        a, b = spec.a
        c = spec.b[0]
        G = api.gamma
        known = {}
        if point == "infinity":
            known = {str(_simp(a)): G(c) * G(b - a) / (G(b) * G(c - a)), str(_simp(b)): G(c) * G(a - b) / (G(a) * G(c - b))}
        else:
            known = {"0": G(c) * G(c - a - b) / (G(c - a) * G(c - b)),
                     str(_simp(c - a - b)): G(c) * G(a + b - c) / (G(a) * G(b))}
        for j, (lam, k) in enumerate(els):
            exact[j] = known.get(str(_simp(lam)))
        status = "exact (DLMF 15.8.2 / 15.10.21), checked against the certified connection matrix"
    consts = {}
    pieces = []
    for j, (lam, k) in enumerate(els):
        name = f"C{j + 1}"
        if exact[j] is not None:
            if not K[j].agrees(_mp(exact[j], digits + 10), max(5, digits - 5)):
                raise NoCertifiedMethod(f"connection constant {name} disagrees with its closed form")
        consts[name] = dict(exact=exact[j], ball=K[j], element=f"t^({lam}) log^{k}(t)/{math.factorial(k)} + ...",
                            status=status if exact[j] is not None else "certified numerically by path transport")
        sym = exact[j] if exact[j] is not None else api.symbol(name)
        series = number(0)
        for n in range(terms):
            for l in range(len(U[j][n])):
                cf = U[j][n][l]
                if _is0(cf):
                    continue
                series = series + cf * tvar ** n * logt ** l / math.factorial(l)
        pieces.append(sym * tpow(leaders[j]) * series)
    formal = api.add(*pieces)
    # leading terms: the smallest real part of the exponent at infinity (largest |t^lam|), resp. at 1
    re = [(_cnum_safe(lam).real, j) for j, (lam, k) in enumerate(els)]
    lo = min(r for r, _ in re)
    lead = api.add(*[(exact[j] if exact[j] is not None else api.symbol(f"C{j + 1}")) * tpow(els[j][0]) *
                     (logt ** els[j][1] / math.factorial(els[j][1]) if els[j][1] else 1)
                     for r, j in re if abs(r - lo) < 1e-12])
    sector = Sector(-math.pi, math.pi, "the whole principal sheet (convergent: "
                    + ("|z| > 1" if point == "infinity" else "|1 - z| < 1") + "); on the cut z > 1 the limit from below",
                    convergent=True)

    def bound_at(z):
        import mpmath
        zc = complex(z)
        t = -1 / zc if point == "infinity" else 1 - zc
        L = abs(complex(mpmath.log(-zc) if point == "infinity" else mpmath.log(1 - zc))) + 1e-12
        rem = _core.holo_frobenius_remainder(basis.to_core(), terms, abs(t) * (1 + 1e-12), L, 30)
        tot = 0.0
        for j, (lam, k) in enumerate(els):
            lc = complex(_cnum_safe(leaders[j]))
            mag = abs(t) ** lc.real * math.exp(math.pi * abs(lc.imag))
            tot += K[j].abs_upper() * mag * rem[j]
        return tot * (1 + 1e-10)

    def evaluator(z, dps):
        import mpmath
        with mpmath.workdps(dps + 15):
            zc = _mp(z, dps + 15)
            if point == "infinity":
                lg = mpmath.log(-zc)
                tt, lt = -1 / zc, -lg
            else:
                lg = mpmath.log(1 - zc)
                tt, lt = 1 - zc, lg
            tot = mpmath.mpc(0)
            for j, (lam, k) in enumerate(els):
                lamv = _mp(leaders[j], dps + 15)
                pw = mpmath.exp(-lamv * lg) if point == "infinity" else mpmath.exp(lamv * lg)
                s = mpmath.mpc(0)
                for n in range(terms):
                    for l in range(len(U[j][n])):
                        cf = U[j][n][l]
                        if _is0(cf):
                            continue
                        s += _mp(cf, dps + 15) * tt ** n * lt ** l / math.factorial(l)
                tot += K[j].to_mpc(dps + 15) * pw * s
            return tot, bound_at(complex(zc))

    rb = RemainderBound("certified", "the kernel's geometric majorant of the Frobenius tails beyond n = terms, times "
                        "|C_j| |t^lambda_j| (convergent expansion)", bound_at)
    return AsymptoticExpansion(F, var, limit, direction, terms, formal, lead, sector, rb, consts, [], [],
                               [f"basis: {basis.describe()}",
                                "C_j: coefficients of F in that basis along the path " + str(cm.path)],
                               "numerically_enclosed", evaluator)


def _cnum_safe(e):
    from .continuation import _cnum
    return _cnum(e)


def _symbolic_2f1(spec, F, var, limit, direction, terms):
    a, b = spec.a
    c = spec.b[0]
    G = api.gamma
    if limit == "infinity":
        def ser(x, y, w):
            return api.add(*[_poch(x, n) * _poch(y, n) / (_poch(w, n) * math.factorial(n)) * var ** (-n)
                             for n in range(terms)])
        B1 = G(c) * G(b - a) / (G(b) * G(c - a))
        B2 = G(c) * G(a - b) / (G(a) * G(c - b))
        t1 = B1 * (-var) ** (-a) * ser(a, a - c + 1, a - b + 1)
        t2 = B2 * (-var) ** (-b) * ser(b, b - c + 1, b - a + 1)
        consts = {"B1": dict(exact=B1, status="DLMF 15.8.2"), "B2": dict(exact=B2, status="DLMF 15.8.2")}
        lead = B1 * (-var) ** (-a) + B2 * (-var) ** (-b)
        val = ["assumes a - b not an integer (resonant: logarithms; use numeric parameters or "
               "hyper_parameter_limit)", "|ph(-z)| < pi; convergent for |z| > 1"]
        sector = Sector(-math.pi, math.pi, "the principal sheet (|ph(-z)| < pi), convergent for |z| > 1", True)
    else:
        def ser(x, y, w):
            return api.add(*[_poch(x, n) * _poch(y, n) / (_poch(w, n) * math.factorial(n)) * (1 - var) ** n
                             for n in range(terms)])
        A1 = G(c) * G(c - a - b) / (G(c - a) * G(c - b))
        A2 = G(c) * G(a + b - c) / (G(a) * G(b))
        t1 = A1 * ser(a, b, a + b - c + 1)
        t2 = A2 * (1 - var) ** (c - a - b) * ser(c - a, c - b, c - a - b + 1)
        consts = {"A1": dict(exact=A1, status="DLMF 15.10.21"), "A2": dict(exact=A2, status="DLMF 15.10.21")}
        lead = A1 + A2 * (1 - var) ** (c - a - b)
        val = ["assumes c - a - b not an integer (resonant: logarithms)", "|ph(1-z)| < pi; convergent for |1-z| < 1"]
        sector = Sector(-math.pi, math.pi, "the principal sheet, convergent for |1 - z| < 1", True)
    rb = RemainderBound("certified", "convergent hypergeometric series: tail <= |first omitted term|/(1 - q) once "
                        "the term ratio is below q < 1 (numeric bound needs numeric parameters)")
    return AsymptoticExpansion(F, var, limit, direction, terms, t1 + t2, lead, sector, rb, consts, [], [], val,
                               "symbolically_certified")


# ============================================================================================== Kummer


def _kummer(spec: HyperSpec, F, var, direction, terms, regularized):
    a, b = spec.a[0], spec.b[0]
    z = var
    sU = api.add(*[_poch(a, s) * _poch(a - b + 1, s) / math.factorial(s) * (-z) ** (-s) for s in range(terms)])
    if spec.kind == "u":
        formal = z ** (-a) * sU
        lead = z ** (-a)
        sector = Sector(-1.5 * math.pi, 1.5 * math.pi, "|ph z| <= 3 pi/2 - delta (DLMF 13.7.3); |ph z| > pi is on "
                        "sheets continued across the cut (-oo, 0]")
        stokes, anti = [-math.pi, math.pi], [-math.pi / 2, math.pi / 2]
        numeric = _numeric(a) and _numeric(b)

        def bound_at(zz):
            import mpmath
            zc = complex(zz)
            th = math.atan2(zc.imag, zc.real)
            av, bv = complex(_mp(a, 30)), complex(_mp(b, 30))
            r = abs(bv - 2 * av)
            sig = r / abs(zc)
            if abs(th) > math.pi / 2 + 1e-15 or sig > 0.5:
                return None
            alpha = 1 / (1 - sig)
            rho = abs(2 * av * av - 2 * av * bv + bv) / 2 + sig * (1 + sig / 4) / (1 - sig) ** 2
            n = terms
            with mpmath.workdps(30):
                pa = abs(mpmath.rf(av, n) * mpmath.rf(av - bv + 1, n)) / mpmath.factorial(n)
                zpow = abs(zc) ** (av.real + n) * math.exp(-av.imag * th)
                return float(2 * alpha * pa / zpow * mpmath.exp(2 * alpha * rho / abs(zc))) * (1 + 1e-12)

        th = float(direction)
        certified_dir = abs(th) <= math.pi / 2
        if numeric and certified_dir:
            rb = RemainderBound("certified", "DLMF 13.7.5 (Olver): |eps_n(z)| <= 2 alpha |(a)_n (a-b+1)_n / (n! z^(a+n))| "
                                "exp(2 alpha rho/|z|), applied for |ph z| <= pi/2 and |z| >= 2|b - 2a| (at(z) is None "
                                "elsewhere)", bound_at)
            trust = "numerically_enclosed"
        else:
            def heur(zz):
                import mpmath
                zc = complex(zz)
                av, bv = complex(_mp(a, 30)), complex(_mp(b, 30))
                with mpmath.workdps(30):
                    return float(abs(mpmath.rf(av, terms) * mpmath.rf(av - bv + 1, terms) / mpmath.factorial(terms)
                                     * mpmath.power(zc, -av - terms)))
            rb = RemainderBound("heuristic", "the first omitted term (no proved bound in this direction; DLMF 13.7.5's "
                                "regions R2/R3 are not used)", heur if numeric else None)
            trust = "heuristic"
        consts = {}

        def evaluator(zz, dps):
            import mpmath
            with mpmath.workdps(dps + 15):
                zc = _mp(zz, dps + 15)
                av, bv = _mp(a, dps + 15), _mp(b, dps + 15)
                s = sum(mpmath.rf(av, k) * mpmath.rf(av - bv + 1, k) / mpmath.factorial(k) * (-zc) ** (-k)
                        for k in range(terms))
                return mpmath.power(zc, -av) * s, rb.at(complex(zc)) if rb.at else None
        val = ["DLMF 13.7.3: U(a,b,z) ~ z^(-a) sum (a)_s (a-b+1)_s / s! (-z)^(-s)"]
        return AsymptoticExpansion(F, var, "infinity", direction, terms, formal, lead, sector, rb, consts, stokes,
                                   anti, val, trust, evaluator if numeric else None)
    # Kummer M (1F1): DLMF 13.7.2 for M/Gamma(b)
    th = float(direction)
    sign = 1 if th > 0 else -1 if th < 0 else 1
    sM = api.add(*[_poch(1 - a, s) * _poch(b - a, s) / math.factorial(s) * z ** (-s) for s in range(terms)])
    pref = number(1) if regularized else api.gamma(b)
    e1 = api.exp(z) * z ** (a - b) / api.gamma(a)
    e2 = api.exp(sign * pi * I * a) * z ** (-a) / api.gamma(b - a)
    formal = pref * (e1 * sM + e2 * sU)
    lead = pref * (e1 if abs(th) < math.pi / 2 else (e2 if abs(th) > math.pi / 2 else e1 + e2))
    if sign > 0:
        sector = Sector(-0.5 * math.pi, 1.5 * math.pi, "upper sign e^(+pi i a): -pi/2 + delta <= ph z <= 3pi/2 - delta "
                        "(DLMF 13.7.2)")
    else:
        sector = Sector(-1.5 * math.pi, 0.5 * math.pi, "lower sign e^(-pi i a): -3pi/2 + delta <= ph z <= pi/2 - delta "
                        "(DLMF 13.7.2)")
    numeric = _numeric(a) and _numeric(b)

    def heur(zz):
        import mpmath
        zc = complex(zz)
        av, bv = complex(_mp(a, 30)), complex(_mp(b, 30))
        with mpmath.workdps(30):
            t1 = abs(mpmath.exp(zc) * mpmath.power(zc, av - bv - terms) * mpmath.rf(1 - av, terms) * mpmath.rf(bv - av, terms)
                     / (mpmath.gamma(av) * mpmath.factorial(terms)))
            t2 = abs(mpmath.power(zc, -av - terms) * mpmath.rf(av, terms) * mpmath.rf(av - bv + 1, terms)
                     / (mpmath.gamma(bv - av) * mpmath.factorial(terms))) * math.exp(math.pi * abs(av.imag))
            g = 1 if regularized else abs(mpmath.gamma(bv))
            return float(g * (t1 + t2))
    rb = RemainderBound("heuristic", "the first omitted terms of both series (no proved bound implemented for M)",
                        heur if numeric else None)

    def evaluator(zz, dps):
        import mpmath
        with mpmath.workdps(dps + 15):
            zc = _mp(zz, dps + 15)
            av, bv = _mp(a, dps + 15), _mp(b, dps + 15)
            s1 = sum(mpmath.rf(1 - av, k) * mpmath.rf(bv - av, k) / mpmath.factorial(k) * zc ** (-k) for k in range(terms))
            s2 = sum(mpmath.rf(av, k) * mpmath.rf(av - bv + 1, k) / mpmath.factorial(k) * (-zc) ** (-k)
                     for k in range(terms))
            v = mpmath.exp(zc) * mpmath.power(zc, av - bv) / mpmath.gamma(av) * s1 + \
                mpmath.exp(sign * mpmath.pi * 1j * av) * mpmath.power(zc, -av) / mpmath.gamma(bv - av) * s2
            if not regularized:
                v *= mpmath.gamma(bv)
            return v, heur(complex(zc))
    val = ["DLMF 13.7.2 for M(a,b,z)/Gamma(b); the sign of e^(+-pi i a) follows the direction (both agree up to "
           "exponentially small terms for |ph z| < pi/2)"]
    return AsymptoticExpansion(F, var, "infinity", direction, terms, formal, lead, sector, rb, {},
                               [0.0, -math.pi, math.pi], [-math.pi / 2, math.pi / 2], val, "heuristic",
                               evaluator if numeric else None)


# ============================================================================================== API


def hyper_asymptotic(F, variable=None, limit="infinity", direction=0, terms: int = 8, parameters: str = "fixed",
                     branch=None, require_remainder_bound: bool = False, digits: int = 30) -> AsymptoticExpansion:
    """The expansion of a hypergeometric function as its argument tends to ``limit`` ("infinity"/oo, or 1 for
    q+1Fq) along ``direction`` (ph z, radians), with ``terms`` terms per series.

    Returns an AsymptoticExpansion: ``formal_series`` (an Expr in ``variable``), ``leading``, ``sector``,
    ``connection_constants`` (exact where known, else certified balls), ``remainder_bound`` (kind "certified" or
    "heuristic"), ``stokes_lines``/``anti_stokes_lines`` (Kummer), ``validity``, ``evaluate(z)``.
    ``require_remainder_bound=True`` raises NoCertifiedMethod when no proved bound applies. Only principal
    branches (branch=None) are implemented; continued sheets go through hyper_continue.
    """
    if branch not in (None, "principal"):
        raise BranchRequired("asymptotic expansions are given on the principal sheet; continue the germ with "
                             "hyper_continue for other sheets")
    if parameters != "fixed":
        raise UnsupportedDomainError("only fixed parameters are implemented (large-parameter asymptotics: HG4)")
    if limit is api.oo or limit in ("oo", "inf", "infinity"):
        limit = "infinity"
    spec = hyper_spec(F, z=variable)
    var = variable if variable is not None else spec.z
    if var is None or not isinstance(var, Expr) or var.kind != "symbol":
        raise UnsupportedDomainError("give the variable: hyper_asymptotic(F, z, ...)")
    is_kummer = spec.kind == "u" or (spec.kind == "pfq" and spec.p == 1 and spec.q == 1)
    if is_kummer:
        if limit != "infinity":
            raise UnsupportedDomainError("Kummer functions: limit='infinity' (z = 0 is a regular point/series)")
        A = _kummer(spec, F, var, direction, terms, spec.regularized)
    elif spec.kind == "pfq" and spec.p == spec.q + 1:
        if limit not in ("infinity", 1) and not (isinstance(limit, Expr) and limit == 1):
            raise UnsupportedDomainError("limit must be 'infinity' or 1")
        limit = "infinity" if limit == "infinity" else 1
        numeric = all(_numeric(x) for x in (*spec.a, *spec.b))
        if spec.regularized:
            raise UnsupportedDomainError("expand the ordinary function (regularized = F / prod Gamma(b))")
        if numeric:
            A = _regular_expansion(spec, F, var, limit, float(direction), terms, digits)
        elif spec.p == 2:
            A = _symbolic_2f1(spec, F, var, limit, float(direction), terms)
        else:
            raise UnsupportedDomainError("symbolic parameters: implemented for 2F1 (numeric parameters for q+1Fq)")
    else:
        raise UnsupportedDomainError("hyper_asymptotic covers q+1Fq (z -> oo, z -> 1) and Kummer U, M (z -> oo); "
                                     "0F1 and other pFq: HG4")
    if require_remainder_bound and A.remainder_bound.kind != "certified":
        raise NoCertifiedMethod("no proved remainder bound for this expansion in this direction",
                                hint="drop require_remainder_bound, or use a direction with |ph z| <= pi/2 for U")
    return A
