"""Asymptotic expansions of hypergeometric functions with sectors and remainder bounds (HG-10; HGE-1 §7).

- q+1Fq at z -> oo and z -> 1 (regular singular points): F = sum_j C_j y_j with the canonical Frobenius basis y_j
  at the point (logarithms when exponents differ by integers: resonant a - b at oo, c - a - b at 1) and certified
  connection constants C_j from the path transport (hypergeom.continuation); for 2F1 off resonance the constants
  are also given exactly (DLMF 15.8.2, 15.10.21). These expansions converge (|z| > 1, |1 - z| < 1), so the sector
  is the whole principal sheet and the remainder bound is certified (the kernel's majorant of the tail).
- q+1Fq at and near z = 1 (HG4): ``pfq_near_one`` (certified values on, near and across |z| = 1, z = 1 itself when
  Re s > 0), ``hyper_unit_argument`` (generic / zero-balanced / integer-balanced behaviour with exact leading
  terms and certified connection constants), ``buhring_coefficients`` / ``buhring_value_at_one`` (Buhring's
  continuation formula with Norlund's coefficients, an independent numerical cross-check).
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
from ..errors import BranchRequired, NoCertifiedMethod, ResonanceNeedsLimit, UnsupportedDomainError
from .continuation import (CBall, HyperSpec, LocalBasis, _as_expr, _int_value, _is0, _simp, hyper_connection_matrix,
                           hyper_spec, hyper_system, qqi)

__all__ = ["AsymptoticExpansion", "AsymptoticTerm", "Sector", "RemainderBound", "hyper_asymptotic", "UnitArgument",
           "hyper_unit_argument", "pfq_near_one", "buhring_coefficients", "buhring_value_at_one"]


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
    refs = [None] * len(els)
    if point == 1 and spec.p == spec.q + 1 and spec.q >= 2:
        # HG4: closed forms at z = 1 for q+1Fq (Buhring/Norlund; see hyper_unit_argument)
        for j, (e, ref, st) in _unit_exact_constants(spec, els).items():
            exact[j], refs[j] = e, ref
        if any(x is not None for x in exact):
            status = "exact (Buhring/Norlund at unit argument), checked against the certified connection matrix"
    consts = {}
    pieces = []
    for j, (lam, k) in enumerate(els):
        name = f"C{j + 1}"
        if exact[j] is not None:
            ref = refs[j] if refs[j] is not None else _mp(exact[j], digits + 10)
            if not K[j].agrees(ref, max(5, min(digits, 40) - 5)):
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


# ============================================================================================== q+1Fq at z = 1 (HG4)
#
# Buhring's continuation formula (W. Buhring, SIAM J. Math. Anal. 18 (1987) 1227; Proc. AMS 114 (1992) 145;
# Buhring and Srivastava, arXiv:math/0102032, eqs. 2.9-2.16, 3.1, 3.15, 4.1-4.5): with s = sum b - sum a,
#
#   prod Gamma(a)/prod Gamma(b) q+1Fq(a; b; z) = sum_n g_n(0) (1 - z)^n + (1 - z)^s sum_n g_n(s) (1 - z)^n
#
# for s not an integer, |1 - z| < 1, |ph(1 - z)| < pi, where
#
#   g_n(r) = (-1)^n Gamma(a1 + r + n) Gamma(a2 + r + n) Gamma(s - 2r - n) / (Gamma(a1 + s) Gamma(a2 + s) n!)
#            * sum_k (s - r - n)_k / ((a1 + s)_k (a2 + s)_k) A_k^(q),
#
# A_k^(q) Norlund's coefficients (recursion below; A^(1) = delta_k0, A^(2)_k = (b2 - a3)_k (b1 - a3)_k / k!), g_0(s) =
# Gamma(-s) for every q (Norlund 1955), the k-series terminates for r = s and converges like k^(-1-n-Re a3) for
# r = 0 (Re a_j > 0, j >= 3). Integer s gives logarithms: s = 0 (zero-balanced) -prod Gamma(b)/prod Gamma(a)
# log(1 - z) + L, L = prod Gamma(b)/prod Gamma(a) (2 psi(1) - psi(a1) - psi(a2) + B), B(2) = (b1 - a3)(b2 - a3)/(a1 a2)
# 4F3(b1 - a3 + 1, b2 - a3 + 1, 1, 1; a1 + 1, a2 + 1, 2; 1); s = m > 0: F(1) finite, the first logarithm is
# (-1)^(m+1)/m! prod Gamma(b)/prod Gamma(a) (1 - z)^m log(1 - z); s = -m < 0: F ~ prod Gamma(b) Gamma(m)/prod Gamma(a)
# (1 - z)^(-m).
#
# Certified values come from the path transport of HG3 (continuation.py): F(z) = sum_j C_j y_j(z) with the
# canonical Frobenius basis y_j at z = 1 and the certified connection constants C_j of the series at 0; at z = 1
# itself F(1) = C_(exponent 0, no log) when Re s > 0. The closed forms above are cross-checks (independent
# numerics: mpmath / Norlund series with Levin acceleration) and the exact structure of the expansion.


def _unit_spec(F, b=None) -> HyperSpec:
    spec = hyper_spec((list(F), list(b))) if b is not None else hyper_spec(F)
    if spec.kind != "pfq" or spec.p != spec.q + 1:
        raise UnsupportedDomainError("unit-argument expansions are for q+1Fq (p = q + 1)",
                                     hint="pass (a_list, b_list) with len(a_list) = len(b_list) + 1")
    return spec


def _balance(spec: HyperSpec) -> Expr:
    return _simp(api.add(*spec.b) - api.add(*spec.a)) if spec.b else _simp(-api.add(*spec.a))


def _gamma_ratio(spec: HyperSpec) -> Expr:
    G = api.gamma
    num = api.mul(*[G(x) for x in spec.b]) if spec.b else number(1)
    den = api.mul(*[G(x) for x in spec.a])
    return num / den


def _terminating(spec: HyperSpec) -> bool:
    return any((_int_value(x) is not None and _int_value(x) <= 0) for x in spec.a)


def _reorder_for_buhring(spec: HyperSpec):
    """(a1, a2, a3.., b): a1, a2 the upper parameters with the smallest real parts, so that the Norlund series
    (which needs Re a_j > 0 for j >= 3 and converges like k^(-1-Re a3)) converges fastest."""
    a = sorted(spec.a, key=lambda x: _cnum_safe(x).real)
    s = _balance(spec)

    def bad(x):   # Gamma(a_i + s) in the denominators of g_n(r): a nonpositive integer degenerates the formula
        n = _int_value(_simp(x + s))
        return n is not None and n <= 0
    import itertools
    for i, j in itertools.combinations(range(len(a)), 2):
        if not (bad(a[i]) or bad(a[j])):
            rest = [a[k] for k in range(len(a)) if k not in (i, j)]
            return a[i], a[j], rest, list(spec.b)
    return a[0], a[1], a[2:], list(spec.b)


def _norlund(a_rest, b, K: int, dps: int) -> list:
    """Norlund's coefficients A_0..A_(K-1) of q+1Fq (q = len(b), upper parameters a3.. = a_rest; Buhring 1992, the
    recursion behind eq. 2.13 of arXiv:math/0102032):
    A^(q)_k = (S)_k (b1 - a3)_k / k! sum_j (-k)_j / ((S)_j (1 + a3 - b1 - k)_j) A^(q-1)_j(a4..; b2..),
    S = b2 + ... + bq - a3 - ... - a_(q+1), and A^(1) = delta_k0."""
    import mpmath
    with mpmath.workdps(dps):
        if len(b) == 1:
            return [mpmath.mpf(1)] + [mpmath.mpf(0)] * (K - 1)
        inner = _norlund(a_rest[1:], b[1:], K, dps)
        a3, b1 = a_rest[0], b[0]
        S = mpmath.fsum(b[1:]) - mpmath.fsum(a_rest)
        out = []
        for k in range(K):
            pre = mpmath.rf(S, k) * mpmath.rf(b1 - a3, k) / mpmath.factorial(k)
            acc = mpmath.mpf(0)
            term = mpmath.mpf(1)
            for j in range(k + 1):
                if j:
                    term *= (-k + j - 1) / ((S + j - 1) * (1 + a3 - b1 - k + j - 1))
                acc += term * inner[j]
            out.append(pre * acc)
        return out


def _levin(terms, tol):
    """Levin's u-transform applied incrementally to the partial sums of ``terms`` (mpmath); returns (estimate,
    error estimate) at the first n with error < tol, else the best seen."""
    import mpmath
    L = mpmath.levin(method="levin", variant="u")
    S, acc, best = [], mpmath.mpf(0), None
    for n, x in enumerate(terms):
        acc += x
        S.append(acc)
        if n < 3:
            continue
        try:
            v, e = L.update_psum(S)
        except (ValueError, ZeroDivisionError):
            continue
        if best is None or e < best[1]:
            best = (v, e)
        if e < tol * max(1, abs(v)):
            break
    if best is None:
        return acc, mpmath.inf
    return best


def buhring_coefficients(F, b=None, nmax: int = 3, digits: int = 20, kmax: int = 120) -> dict:
    """The coefficients g_n(0), g_n(s) (n < nmax) of Buhring's continuation formula for q+1Fq at z = 1 (s not an
    integer; see the section comment), by Norlund's coefficients: g_n(s) exactly terminating, g_n(0) by the
    algebraically convergent k-series with Levin's u-transform (kmax terms; for q = 2 the closed form through a
    3F2 at unit argument, eq. 3.15, summed by mpmath; for q >= 3 the Levin estimate is unreliable because the
    k-series mixes several algebraic rates — compare with the certified constants). mpmath numbers (heuristic: no
    remainder bound; the certified values are the connection constants of ``hyper_unit_argument``). Keys "g0",
    "gs", "s", "order" (the parameter order a1, a2, a3.. used), "estimated_error" (Levin's estimate per g_n(0))."""
    import mpmath
    spec = _unit_spec(F, b)
    s_e = _balance(spec)
    if _int_value(s_e) is not None:
        raise ResonanceNeedsLimit("Buhring's two-series formula needs a non-integer s = sum b - sum a "
                                   "(integer s: logarithms; use hyper_unit_argument)")
    dps = 2 * digits + 30
    with mpmath.workdps(dps):
        a1e, a2e, rest_e, b_e = _reorder_for_buhring(spec)
        a1, a2 = _mp(a1e, dps), _mp(a2e, dps)
        rest = [_mp(x, dps) for x in rest_e]
        bb = [_mp(x, dps) for x in b_e]
        s = _mp(s_e, dps)
        if spec.q == 2:      # g_n(0) by the 3F2(1) closed form; g_n(s) terminates after n + 1 terms
            kmax = max(nmax + 1, 2)
        A = _norlund(rest, bb, kmax, dps) if spec.q >= 2 else [mpmath.mpf(1)] + [mpmath.mpf(0)] * (kmax - 1)

        def g(n, r):
            if spec.q == 2 and r == 0:   # Buhring 1987 (eq. 3.15): a 3F2 at unit argument of balance a3 + n
                b1, b2 = bb
                val = ((-1) ** n * mpmath.gamma(a1 + n) * mpmath.gamma(a2 + n) * mpmath.gamma(s - n)
                       / (mpmath.gamma(a1 + s) * mpmath.gamma(a2 + s) * mpmath.factorial(n))
                       * mpmath.hyp3f2(b1 - rest[0], b2 - rest[0], s - n, a1 + s, a2 + s, 1))
                return val, mpmath.mpf(0)
            pre = (-1) ** n * mpmath.gamma(a1 + r + n) * mpmath.gamma(a2 + r + n) * mpmath.gamma(s - 2 * r - n) / (
                mpmath.gamma(a1 + s) * mpmath.gamma(a2 + s) * mpmath.factorial(n))
            terms, t = [], mpmath.mpf(1)
            K = kmax if r == 0 else min(kmax, n + 1)
            for k in range(K):
                if k:
                    t *= (s - r - n + k - 1) / ((a1 + s + k - 1) * (a2 + s + k - 1))
                terms.append(t * A[k])
            if r != 0 or spec.q == 1:
                return pre * mpmath.fsum(terms), mpmath.mpf(0)
            est, err = _levin(terms, mpmath.mpf(10) ** (-digits - 5))
            return pre * est, abs(pre) * err

        g0, err0 = zip(*[g(n, 0) for n in range(nmax)])
        gs = [g(n, s)[0] for n in range(nmax)]
    return dict(g0=list(g0), gs=gs, s=s_e, order=(a1e, a2e, *rest_e), estimated_error=list(err0))


def _unit_connection(spec: HyperSpec, digits: int):
    """(system, basis at 1, column C of the series at 0 in that basis) — certified by the path transport."""
    sys_ = hyper_system(spec)
    basis = sys_.local_basis(1)
    cm = hyper_connection_matrix(spec, 0, 1, digits=digits)
    idx0 = sys_.analytic_index(sys_.local_basis(0))
    return sys_, basis, cm.matrix.column(idx0), cm


def _from_api_ball(bl) -> CBall:
    from .mb import _cb
    return _cb(bl)


def pfq_near_one(a, b, z, digits: int = 30, crosscheck: bool = False) -> CBall:
    """Certified value of q+1Fq(a; b; z) on, near and across the unit circle, including z = 1 itself (principal
    branch: cut z in (1, oo), continuous from below as Mathematica). For the planner (hyper_eval) where the heads'
    Arb evaluation raises NoCertifiedMethod (|z| >= 1).

    - z = 1: F(1) = C_0, the coefficient of the analytic element t^0 of the Frobenius basis at 1 (t = 1 - z) in the
      certified connection of the series at 0, when Re(s) > 0 (s = sum b - sum a); for Re(s) <= 0 the series
      diverges at 1 (UndefinedValueError: a pole, a logarithmic singularity or no limit);
    - |1 - z| < 1/2: F(z) = sum_j C_j y_j(z), the Frobenius elements at 1 transported from 1 to z (the logarithmic
      ones included for integer s);
    - otherwise: the principal germ at z (certified Taylor transport from 0, hypergeom.germ).

    Terminating series are summed exactly (Arb, the heads). Parameters and z must be exact numbers (z a Gaussian
    rational). ``crosscheck=True`` also computes the value by the other route and requires overlap.
    """
    from ..errors import UndefinedValueError
    spec = _unit_spec(list(a), list(b))
    if spec.regularized:
        raise UnsupportedDomainError("pfq_near_one evaluates the ordinary function")
    zq = qqi(_as_expr(z))
    if zq is None:
        raise UnsupportedDomainError("pfq_near_one needs an exact Gaussian-rational z")
    if _terminating(spec):
        return _from_api_ball(api.evaluate(spec.head(zq.expr()), backend="arb", digits=digits))
    for x in spec.b:
        n = _int_value(x)
        if n is not None and n <= 0:
            from ..errors import ParameterPole
            raise ParameterPole(f"pFq has a pole at the lower parameter {x}")
    one = type(zq)(1)
    if zq == one:
        s = _balance(spec)
        sr = _cnum_safe(s).real
        if not sr > 0 or _is0(s):
            raise UndefinedValueError(
                f"{spec.name()} at z = 1: s = sum b - sum a = {s} has Re(s) <= 0, the series diverges "
                "(Re s < 0: a pole-like power (1 - z)^s; s = 0: -log(1 - z); Re s = 0, s != 0: no limit)",
                hint="hyper_unit_argument(...).leading gives the behaviour as z -> 1")
        sys_, basis, C, _ = _unit_connection(spec, digits + 5)
        val = C[basis.index(number(0), 0)]
        if crosscheck:
            if spec.q <= 2:
                ref = buhring_value_at_one(spec, digits=min(digits, 20))
            else:   # the Norlund series mixes several algebraic rates for q >= 3: mpmath's own extrapolation
                import mpmath
                with mpmath.workdps(min(digits, 20) + 20):
                    ref = mpmath.hyper([_mp(x, 60) for x in spec.a], [_mp(x, 60) for x in spec.b], 1)
            if ref is not None and not val.agrees(ref, min(digits, 12)):
                raise NoCertifiedMethod("pfq_near_one: the transport and the independent value at z = 1 disagree")
        return val
    d1 = abs(one - zq)
    near = float(d1) < 0.5
    if near:
        val = _near_one_value(spec, zq, digits)
        if crosscheck:
            from .germ import hyper_germ
            other = hyper_germ(spec, at=zq.expr(), digits=digits).value
            if not val.overlaps(other):
                raise NoCertifiedMethod("pfq_near_one: the two transport routes disagree")
        return val
    from .germ import hyper_germ
    val = hyper_germ(spec, at=zq.expr(), digits=digits).value
    if crosscheck:
        if float(d1) < 1.5:
            other = _near_one_value(spec, zq, digits)
            if not val.overlaps(other):
                raise NoCertifiedMethod("pfq_near_one: the two transport routes disagree")
    return val


def _near_one_value(spec: HyperSpec, zq, digits: int) -> CBall:
    from .continuation import ContinuationPath, connection_matrix
    sys_, basis, C, _ = _unit_connection(spec, digits + 5)
    Y = connection_matrix(sys_, ContinuationPath([type(zq)(1), zq]), basis, None, digits + 5)
    tot = CBall(0)
    for j in range(len(C)):
        tot = tot + C[j] * Y[0, j]
    return tot


def buhring_value_at_one(F, b=None, digits: int = 20, force: bool = False):
    """F(1) by Buhring's generalized Gauss formula (eq. 2.16 of arXiv:math/0102032),
    prod Gamma(a)/prod Gamma(b) F(1) = Gamma(a1) Gamma(a2) Gamma(s)/(Gamma(a1 + s) Gamma(a2 + s)) sum_k (s)_k A_k /
    ((a1 + s)_k (a2 + s)_k), with Levin acceleration (mpmath; heuristic). None when it does not apply (Re s <= 0
    or Re a_j <= 0 for j >= 3). For q >= 3 the k-series mixes several algebraic rates (k^(-1-a3), k^(-1-a4), ...)
    and Levin's transform is unreliable: None unless ``force=True``."""
    import mpmath
    spec = _unit_spec(F, b)
    s_e = _balance(spec)
    if not _cnum_safe(s_e).real > 0:
        return None
    a1e, a2e, rest_e, b_e = _reorder_for_buhring(spec)
    if any(not _cnum_safe(x).real > 0 for x in rest_e):
        return None
    if spec.q >= 3 and not force:
        return None
    dps = 2 * digits + 30
    with mpmath.workdps(dps):
        a1, a2 = _mp(a1e, dps), _mp(a2e, dps)
        rest = [_mp(x, dps) for x in rest_e]
        bb = [_mp(x, dps) for x in b_e]
        s = _mp(s_e, dps)
        K = 120
        A = _norlund(rest, bb, K, dps) if spec.q >= 2 else [mpmath.mpf(1)] + [mpmath.mpf(0)] * (K - 1)
        terms, t = [], mpmath.mpf(1)
        for k in range(K):
            if k:
                t *= (s + k - 1) / ((a1 + s + k - 1) * (a2 + s + k - 1))
            terms.append(t * A[k])
        if spec.q == 1:
            est = mpmath.fsum(terms)
        else:
            est, err = _levin(terms, mpmath.mpf(10) ** (-digits - 5))
        val = mpmath.gamma(a1) * mpmath.gamma(a2) * mpmath.gamma(s) / (mpmath.gamma(a1 + s) * mpmath.gamma(a2 + s)) * est
        for x in spec.b:
            val *= mpmath.gamma(_mp(x, dps))
        for x in spec.a:
            val /= mpmath.gamma(_mp(x, dps))
        return val


@dataclass
class UnitArgument:
    """The behaviour of q+1Fq(a; b; z) at z = 1 (HGE-1 §6.2, H-B09).

    ``s`` = sum b - sum a; ``case`` in "generic" (s not an integer), "zero_balanced" (s = 0), "integer_balanced"
    (s = m != 0, ``m``), "terminating"; ``leading`` the leading behaviour as an Expr in ``variable`` (exact: the
    singular term prod Gamma(b) Gamma(-s)/prod Gamma(a) (1 - z)^s, the logarithm of the balanced cases, F(1) when
    finite); ``value`` F(1) (certified CBall) when Re s > 0; ``exact_value`` a closed form of F(1) when a
    special-case rule gives one (Gauss, Saalschutz, ...); ``constants``: the connection constants C_j (certified
    balls) with closed forms where known; ``validity``; ``evaluate(z)`` = pfq_near_one."""

    spec: object
    variable: Expr
    s: Expr
    case: str
    m: object
    leading: Expr
    value: object
    exact_value: object
    constants: dict
    validity: list
    trust: str = "numerically_enclosed"

    def evaluate(self, z, digits: int = 30) -> CBall:
        return pfq_near_one(self.spec.a, self.spec.b, z, digits=digits)

    def buhring(self, nmax: int = 3, digits: int = 20) -> dict:
        return buhring_coefficients(self.spec, nmax=nmax, digits=digits)

    def explain(self) -> str:
        lines = [f"{self.spec.name()} at z = 1: s = {self.s} ({self.case}" + (f", m = {self.m}" if self.m is not None
                                                                              else "") + ")",
                 f"leading behaviour: {self.leading}"]
        if self.value is not None:
            lines.append(f"F(1) = {self.value}" + (f" = {self.exact_value}" if self.exact_value is not None else ""))
        for k, v in self.constants.items():
            ex = v.get('exact')
            lines.append(f"{k} ({v.get('element', '')}) = {ex if ex is not None else ''} {v.get('ball', '')} "
                         f"[{v.get('status', '')}]")
        lines.extend(self.validity)
        return "\n".join(lines)

    def __repr__(self):
        return f"UnitArgument({self.spec.name()}, s = {self.s}, {self.case}, leading {self.leading})"


def _unit_exact_constants(spec: HyperSpec, els) -> dict:
    """Closed forms of connection constants at z = 1 for the canonical basis elements els [(lambda, k)]:
    index -> (Expr, mpmath reference or None, status)."""
    import mpmath
    G = _gamma_ratio(spec)
    s = _balance(spec)
    m = _int_value(s)
    out = {}
    for j, (lam, k) in enumerate(els):
        if m is None and k == 0 and _is0(_simp(lam - s)):
            out[j] = (_simp(G * api.gamma(-s)), None, "exact: g_0(s) = Gamma(-s) (Norlund 1955; Buhring 1992 eq. 3.1)")
        elif m == 0 and k == 1 and _is0(lam):
            out[j] = (_simp(-G), None, "exact: the logarithm of a zero-balanced series (Buhring-Srivastava eq. 4.2)")
        elif m is not None and m < 0 and k == 0 and _is0(_simp(lam - s)):
            out[j] = (_simp(G * api.gamma(number(-m))), None, "exact: the leading power (1 - z)^s, s = -m")
        elif m is not None and 0 < m < spec.q and k == 1 and _int_value(lam) == m:
            out[j] = (_simp(number((-1) ** (m + 1)) / math.factorial(m) * G), None,
                      "exact: the logarithm (-1)^(m+1)/m! prod Gamma(b)/prod Gamma(a) (1 - z)^m log(1 - z) of an "
                      "m-balanced series (the pole of g_0(s) = Gamma(-s) cancelling against g_m(0))")
    # q = 2: the analytic constants g_n(0) (n = 0, 1) by Buhring's 3F2(1) formula (eq. 3.15), zero-balanced L by eq. 4.5
    if spec.q == 2 and all(_numeric(x) for x in (*spec.a, *spec.b)):
        a1, a2, rest, bl = _reorder_for_buhring(spec)
        a3 = rest[0]
        b1, b2 = bl
        dps = 50
        degenerate = any((_int_value(_simp(x + s)) is not None and _int_value(_simp(x + s)) <= 0) for x in (a1, a2))
        if _cnum_safe(a3).real > 0 and not degenerate:
            for j, (lam, k) in enumerate(els):
                n = _int_value(lam)
                if m is None and k == 0 and n is not None and 0 <= n <= 1:
                    gam = api.gamma
                    hyp = api.hypergeometricPFQ([b1 - a3, b2 - a3, s - n], [a1 + s, a2 + s], 1)
                    e = G * (-1) ** n * gam(a1 + n) * gam(a2 + n) * gam(s - n) / (gam(a1 + s) * gam(a2 + s)
                                                                                  * math.factorial(n)) * hyp
                    with mpmath.workdps(dps):
                        ref = (_mp(G, dps) * (-1) ** n * mpmath.gamma(_mp(a1 + n, dps)) * mpmath.gamma(_mp(a2 + n, dps))
                               * mpmath.gamma(_mp(s - n, dps)) / (mpmath.gamma(_mp(a1 + s, dps)) *
                                                                   mpmath.gamma(_mp(a2 + s, dps)) * math.factorial(n))
                               * mpmath.hyp3f2(_mp(b1 - a3, dps), _mp(b2 - a3, dps), _mp(s - n, dps),
                                               _mp(a1 + s, dps), _mp(a2 + s, dps), 1))
                    out[j] = (e, ref, "exact: Buhring 1987 (eq. 3.15 of arXiv:math/0102032), a 3F2 at unit argument "
                              "of balance a3 + n; checked against mpmath")
                if m == 0 and k == 0 and _is0(lam):
                    hyp = api.hypergeometricPFQ([b1 - a3 + 1, b2 - a3 + 1, 1, 1], [a1 + 1, a2 + 1, 2], 1)
                    psi = lambda x: api.polygamma(0, x)   # noqa: E731
                    B = (b1 - a3) * (b2 - a3) / (a1 * a2) * hyp
                    e = G * (2 * psi(number(1)) - psi(a1) - psi(a2) + B)
                    with mpmath.workdps(dps):
                        Bv = (_mp((b1 - a3) * (b2 - a3) / (a1 * a2), dps) *
                              mpmath.hyper([_mp(b1 - a3 + 1, dps), _mp(b2 - a3 + 1, dps), 1, 1],
                                           [_mp(a1 + 1, dps), _mp(a2 + 1, dps), 2], 1))
                        ref = _mp(G, dps) * (2 * mpmath.digamma(1) - mpmath.digamma(_mp(a1, dps))
                                             - mpmath.digamma(_mp(a2, dps)) + Bv)
                    out[j] = (e, ref, "exact: Ramanujan / Buhring-Srivastava eqs. 1.3-1.4, 4.5 (a 4F3 at unit argument "
                              "of balance a3); checked against mpmath")
    return out


def hyper_unit_argument(F, b=None, variable=None, digits: int = 30) -> UnitArgument:
    """The behaviour of q+1Fq at z = 1: s = sum b - sum a, the case (generic / zero-balanced / integer-balanced /
    terminating), the exact leading behaviour, F(1) (certified) when Re s > 0, and the certified connection
    constants with closed forms (Gamma(-s) prod Gamma(b)/prod Gamma(a) for the singular element; the logarithm
    coefficient of the balanced cases; for 3F2 the analytic constants through Buhring's 3F2(1) formula and the
    zero-balanced constant through a 4F3(1)). ``F``: a head with numeric parameters (or (a_list, b_list))."""
    spec = _unit_spec(F, b)
    for x in spec.b:
        n = _int_value(x)
        if n is not None and n <= 0 and not _terminating(spec):
            from ..errors import ParameterPole
            raise ParameterPole(f"pFq has a pole at the lower parameter {x}")
    z = variable if variable is not None else (spec.z if isinstance(spec.z, Expr) and spec.z.kind == "symbol"
                                               else api.symbol("z"))
    s = _balance(spec)
    G = _gamma_ratio(spec)
    m = _int_value(s)
    validity = ["principal branch: |ph(1 - z)| < pi (on the cut z > 1 the limit from below)"]
    if _terminating(spec):
        val = pfq_near_one(spec.a, spec.b, 1, digits=digits)
        return UnitArgument(spec, z, s, "terminating", None, spec.head(1), val, None, {}, validity + [
            "a terminating series: a polynomial, finite everywhere"], "numerically_enclosed")
    t = 1 - z
    if m is None:
        case = "generic"
        sing = _simp(G * api.gamma(-s)) * t ** s
    elif m == 0:
        case = "zero_balanced"
        sing = -G * api.log(t)
    elif m > 0:
        case = "integer_balanced"
        sing = number((-1) ** (m + 1)) / math.factorial(m) * G * t ** m * api.log(t)
    else:
        case = "integer_balanced"
        sing = _simp(G * api.gamma(number(-m))) * t ** s
    sr = _cnum_safe(s).real
    value = exact_value = None
    if sr > 0:
        value = pfq_near_one(spec.a, spec.b, 1, digits=digits)
        from .special import simplify as _hsimp
        try:
            cand = _hsimp(spec.head(1))
            if not _core.free_symbols(cand) and not _has_hyper(cand):
                exact_value = cand
        except Exception:  # noqa: BLE001 - no rule applies
            exact_value = None
    leading = (value_expr(value, exact_value) + sing) if value is not None else sing
    if m == 0:
        leading = sing + api.symbol("L")
        validity.append("L: the constant term (constants['C' of the t^0 element]); "
                        "F = -prod Gamma(b)/prod Gamma(a) log(1 - z) + L + O((1 - z) log(1 - z))")
    # certified connection constants with closed forms
    consts = {}
    try:
        sys_, basis, C, cm = _unit_connection(spec, digits + 5)
        els = basis.elements
        known = _unit_exact_constants(spec, els)
        for j, (lam, k) in enumerate(els):
            name = f"C{j + 1}"
            entry = dict(element=f"t^({lam}) log^{k}(t)/{math.factorial(k)} + ...", ball=C[j], exact=None,
                         status="certified numerically by path transport")
            if j in known:
                e, ref, status = known[j]
                if ref is None:
                    try:
                        ref = _mp(e, digits + 10)
                    except Exception:  # noqa: BLE001
                        ref = None
                if ref is not None and not C[j].agrees(ref, max(5, min(digits, 25) - 5)):
                    raise NoCertifiedMethod(f"connection constant {name} disagrees with its closed form {e}")
                entry.update(exact=e, status=status + " (agrees with the certified ball)")
            consts[name] = entry
        if m == 0:
            for j, (lam, k) in enumerate(els):
                if _is0(lam) and k == 0:
                    validity.append(f"L = C{j + 1} = {C[j]}")
    except UnsupportedDomainError as exc:
        validity.append(f"connection constants unavailable: {exc}")
    return UnitArgument(spec, z, s, case, m, leading, value, exact_value, consts, validity)


def value_expr(value, exact_value):
    if exact_value is not None:
        return exact_value
    return api.symbol("F1")


def _has_hyper(e) -> bool:
    from .special import describe
    stack, seen = [e], set()
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call" and (describe(n) is not None or n.name.startswith("hypergeometric")):
            return True
        stack.extend(n.args)
    return False
