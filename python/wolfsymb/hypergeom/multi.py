"""Certified values, continuation and monodromy of multivariate Horn functions (HG5; HGE-1 §9.2, §12.6).

The numbers come from C++ (cpp/holonomic/pfaffian.hpp):

- ``holo_horn_sum``: the vector Y = (theta^s F)_s at a point near the origin from the multiple series, with a
  rigorous tail bound (Pochhammer-product coefficients with 0/1 index vectors);
- ``holo_pfaffian_transport``: Y along a polygonal path in C^d avoiding the singular locus, by Taylor steps of the
  restricted matrix ODE D(z(t)) Y' = N(t) Y with majorant tail bounds; a segment meeting the locus is refused.

Conventions:

- the *principal* value at z is the continuation of the series along the radial path s z, 0 < s <= 1 (the
  Mittag-Leffler star of the origin). For F1 this is the Euler-integral domain (C minus [1, inf))^2, for F2 the
  domain {1 not in the parallelogram spanned by 0, x, y}, i.e. Mathematica's principal sheets off the cuts. When
  the radial path meets the singular locus (z on a cut) ``BranchRequired`` is raised: give an explicit path;
- a germ (``MultiGerm``) stores its whole path from the series point and the winding numbers of the path around
  every component f_k of the singular locus (sum of the argument changes of f_k(z(t)) / 2 pi): the abelian
  class in H_1 of the complement. Different winding vectors mean non-homotopic paths; equal vectors do not prove
  homotopy (the fundamental group of the complement is not abelian in general) - the value is always computed
  along the actual path; for the Appell F1 arrangement ``MultiGerm.path_class`` gives the exact homotopy class (a
  word in pi_1 of the complement, braid-group decision) and ``MultiGerm.same_sheet`` decides sheet equality
  (wolfsymb.hypergeom.sheets);
- monodromy: transporting the identity around a closed path gives M with Y(end) = M Y(start) (column vectors in
  the basis Y = (theta^s F)); the continued F is (M Y)_0;
- points on a component through the origin (x = 0, y = 0, x = y for F1, ...) where the germ is analytic:
  ``multi_eval`` restricts the system to that line (A_u = sum_i A_i w_i, finite on the line) and checks the
  residue condition R Y = 0 (R = lim v A_v), which certifies the analytic germ is the one being continued.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from fractions import Fraction

from .. import _core
from .. import api
from ..api import Expr, number, substitute, together
from ..errors import BranchRequired, NoCertifiedMethod, ParameterPole, UnsupportedDomainError
from .continuation import BallMatrix, CBall, ContinuationPath, QQi, _need_qqi, qqi
from .horn import HornSeries, PfaffianSystem, _num, pochhammer_structure
from .numeric import EvalPlan, HyperResult
from .system import E, as_fraction

__all__ = ["MultiGerm", "MultiMonodromy", "NumericSystem", "multi_eval", "multi_germ", "multi_continue",
           "multi_monodromy", "multi_transport", "multi_loop", "multi_path", "winding_numbers", "series_vector"]


# ============================================================================================== points


def _point(z, d: int) -> tuple:
    if isinstance(z, (list, tuple)) and not isinstance(z, QQi) and len(z) == d:
        return tuple(_need_qqi(c) for c in z)
    raise UnsupportedDomainError(f"a point must be a tuple of {d} exact (Gaussian) rational numbers, got {z!r}")


def _pexprs(p) -> list:
    return [c.expr() for c in p]


def _scale(p, s) -> tuple:
    return tuple(c * s for c in p)


# ============================================================================================== numeric systems


def _values(H: HornSeries, values=None) -> dict:
    vals = dict(H.values)
    if values:
        vals.update({(api.symbol(k) if isinstance(k, str) else k): E(v) for k, v in values.items()})
    missing = [p for p in H.parameters if p not in vals]
    if missing:
        raise UnsupportedDomainError("numerical evaluation needs values for the parameters "
                                     + ", ".join(api.to_text(p) for p in missing))
    for p, v in vals.items():
        if api.free_symbols(v):
            raise UnsupportedDomainError(f"the parameter {api.to_text(p)} must be a number, got {api.to_text(v)}")
    return vals


def _mpoly(p: Expr, z) -> list:
    p = api.expand(p)
    if p == 0:
        return []
    out = []
    for key, c in api.coefficients(p, list(z)).items():
        if api.free_symbols(c):
            raise UnsupportedDomainError("pfaffian: a coefficient is not numeric after substitution")
        out.append(([int(k) for k in key], c))
    return out


class NumericSystem:
    """A Pfaffian system with numeric parameters, ready for the C++ transport (``core`` dict), with its singular
    locus (components as polynomials in z with numeric coefficients)."""

    def __init__(self, S: PfaffianSystem):
        if S.parameters and any(api.free_symbols(e) - set(S.variables) for M in S.A for row in M for e in row):
            raise UnsupportedDomainError("NumericSystem: the matrices still contain free parameters")
        self.S = S
        self.variables = S.variables
        self.rank = S.rank
        self.d = S.nvars
        self.locus = S.singular_locus()
        D = S.common_denominator()
        Ns = S.numerators()
        for M in Ns:
            for row in M:
                for e in row:
                    if api.free_symbols(api.fraction(e)[1]) & set(self.variables):
                        raise UnsupportedDomainError("pfaffian: the common denominator does not clear the matrices")
        self.D = D
        self.core = {"nvars": self.d, "rank": self.rank, "den": _mpoly(D, self.variables),
                     "num": [[_mpoly(e, self.variables) for row in M for e in row] for M in Ns]}

    def on_locus(self, p) -> list:
        """The components vanishing at the exact point p."""
        vals = dict(zip(self.variables, _pexprs(p)))
        return [f for f in self.locus if together(substitute(f, vals)) == 0]

    def transport(self, path, right=None, digits: int = 30, safety: float = 0.5) -> dict:
        pts = [_pexprs(p) for p in path]
        rt = None if right is None else [[b.dump if isinstance(b, CBall) else b for b in row] for row in right]
        return _core.holo_pfaffian_transport(self.core, pts, rt, digits, 1 << 16, safety)

    def segment_roots(self, P, Q, digits: int = 20) -> list:
        """Roots of D(P + t (Q - P)) in the t-plane: [(complex centre, radius)]."""
        out = []
        for dump, rad in _core.holo_pfaffian_segment_singularities(self.core, _pexprs(P), _pexprs(Q), digits):
            out.append((complex(CBall.from_dump(dump)), rad))
        return out


_SYSTEM_CACHE: dict = {}


def numeric_system(H: HornSeries, values=None) -> NumericSystem:
    """The numeric Pfaffian system of H at the parameter values (cached). Generic symbolic matrices are
    substituted when no parameter divisor vanishes; otherwise the Groebner basis is recomputed at the point and a
    rank jump raises ResonanceNeedsLimit."""
    vals = _values(H, values)
    key = (tuple(api.to_text(r) for r in H.ratios), tuple(api.to_text(v) for v in H.variables),
           tuple(sorted((api.to_text(k), api.to_text(v)) for k, v in vals.items())))
    hit = _SYSTEM_CACHE.get(key)
    if hit is not None:
        return hit
    S = H.pfaffian()
    bad = [p for p in S.parameter_divisor() if together(substitute(p, vals)) == 0]
    if bad:
        Hs = H.specialize(vals)
        r = Hs.rank
        if r != S.rank:
            from ..errors import ResonanceNeedsLimit
            raise ResonanceNeedsLimit(f"the Horn system has rank {r} at these parameters (generic rank {S.rank}); "
                                      "the generic Pfaffian system does not apply")
        Sn = Hs.pfaffian()
    else:
        try:
            Sn = S.substitute(vals)
        except (ZeroDivisionError, ArithmeticError):
            Sn = H.specialize(vals).pfaffian()
    ns = NumericSystem(Sn)
    if len(_SYSTEM_CACHE) > 256:
        _SYSTEM_CACHE.clear()
    _SYSTEM_CACHE[key] = ns
    return ns


# ============================================================================================== series data


def _structure(H: HornSeries, vals: dict):
    st = pochhammer_structure(H.ratios, H.indices)
    if st is None:
        raise NoCertifiedMethod("the coefficient ratios are not a product of Pochhammer factors with 0/1 index "
                                "vectors: no certified tail bound for the series (initial data)")
    num, den, kappa = st
    num = [(together(substitute(a, vals)), list(ell)) for a, ell in num]
    den = [(together(substitute(b, vals)), list(ell)) for b, ell in den]
    kappa = [together(substitute(k, vals)) for k in kappa]
    for b, _ in den:
        fr = as_fraction(b)
        if fr is not None and fr.denominator == 1 and fr <= 0:
            raise ParameterPole(f"a lower parameter is the non-positive integer {fr}: the series is undefined "
                                "(use the regularised function)")
    return num, den, kappa


def _growth(num, den, d) -> list:
    """G_i of the factorial balance (as in cpp horn_sum): |c_n| <~ prod G_i^{n_i}."""
    nl = [tuple(e) for _, e in num]
    dl = [tuple(e) for _, e in den]
    for v in list(nl):
        if v in dl:
            dl.remove(v)
            nl.remove(v)
    G = [1] * d
    for v in nl:
        s = sum(v)
        for i in range(d):
            if v[i]:
                G[i] *= s
    return G


def series_vector(H: HornSeries, point, digits: int = 30, values=None, basis=None) -> list:
    """The certified vector (theta^s F)(point) over the standard monomials (or ``basis``) from the series (a
    CBall per entry). Raises NoCertifiedMethod when the point is outside the region of the tail bound."""
    vals = _values(H, values)
    d = H.d
    p = _point(point, d)
    num, den, kappa = _structure(H, vals)
    zs = [c.expr() * k for c, k in zip(p, kappa)]
    basis = basis if basis is not None else H.pfaffian().basis
    base = together(substitute(H.base, vals))
    r = _core.holo_horn_sum(d, num, den, base, zs, [list(b) for b in basis], digits)
    return [CBall.from_dump(s) for s in r["dump"]]


def _series_digits(digits: int) -> int:
    """Digits of the initial data: the transport's accuracy test is absolute (2^(-1.5 want) of the column) for
    entries much smaller than the largest one, so the data must be that accurate."""
    return int(1.6 * digits) + 20


def _series_radius(H: HornSeries, vals: dict) -> list:
    """Per-coordinate radii r_i such that the tail bound applies comfortably (g <= 1/8) when |z_i| <= r_i."""
    num, den, kappa = _structure(H, vals)
    G = _growth(num, den, H.d)
    out = []
    for g, k in zip(G, kappa):
        kk = abs(complex(_num(k)))
        out.append(1.0 / (8.0 * g * max(kk, 1e-300)))
    return out


def _start_scale(p, radii) -> Fraction:
    """The largest s = 2^-k (k >= 0) with |s p_i| <= radii[i] for all i."""
    s = Fraction(1)
    for _ in range(200):
        if all(abs(c) * float(s) <= r for c, r in zip(p, radii)):
            return s
        s /= 2
    raise UnsupportedDomainError("cannot find a series start point for this target")


# ============================================================================================== winding numbers


def _restrict_poly(f: Expr, z, P, Q):
    """Coefficients (complex, low to high) of f(P + t (Q - P)) in t."""
    t = api.symbol("tWind")
    sub = {zi: P[i].expr() + t * (Q[i] - P[i]).expr() for i, zi in enumerate(z)}
    g = api.expand(substitute(f, sub))
    cs = api.coefficients(g, [t]) if g != 0 else {}
    deg = max((int(k[0]) for k in cs), default=0)
    out = [0j] * (deg + 1)
    for k, c in cs.items():
        out[int(k[0])] = complex(_num(c))
    return out


def winding_numbers(locus, z, path) -> list:
    """For each component f of ``locus``: (sum over segments of the change of arg f(z(t))) / 2 pi along the
    polygon ``path`` (exact points). Computed from the roots t_j of f(P + t(Q - P)): the change along a segment
    is sum_j arg((1 - t_j) / (-t_j)) (principal value; the segment avoids the roots)."""
    import mpmath as mp
    out = []
    for f in locus:
        w = 0.0
        for P, Q in zip(path, path[1:]):
            if P == Q:
                continue
            cs = _restrict_poly(f, z, P, Q)
            while len(cs) > 1 and abs(cs[-1]) < 1e-300:
                cs.pop()
            if len(cs) <= 1:
                continue
            with mp.workdps(40):
                roots = mp.polyroots(list(reversed([mp.mpc(c) for c in cs])), maxsteps=200, extraprec=200)
            for tj in roots:
                tj = complex(tj)
                if abs(tj) < 1e-300 or abs(1 - tj) < 1e-300:
                    raise UnsupportedDomainError("winding: the path passes through the singular locus")
                w += cmath.phase((1 - tj) / (-tj))
        out.append(w / (2 * math.pi))
    return out


# ============================================================================================== germs


@dataclass
class MultiGerm:
    """A certified germ of a multivariate Horn function: ``point``, ``Y`` (CBalls theta^s F over ``basis``),
    ``value`` (= Y[0] = F), ``path`` (exact points from the series point), ``winding`` ({component text: winding
    number} of the path; the abelian sheet label), ``digits``, ``trust`` ("numerically_enclosed"), ``trace``."""

    series: HornSeries
    values: dict
    point: tuple
    Y: list
    path: list
    winding: dict
    digits: int
    basis: list
    trust: str = "numerically_enclosed"
    trace: list = field(default_factory=list)
    restricted: object = None

    @property
    def value(self) -> CBall:
        return self.Y[0]

    def sheet(self) -> tuple:
        """(point, rounded winding vector): equal sheets are necessary for homotopic paths."""
        return (self.point, tuple(sorted((k, round(v, 6)) for k, v in self.winding.items())))

    def same_class(self, other: "MultiGerm") -> bool:
        """True when the endpoints agree and the winding vectors differ by zero (abelian path class)."""
        if self.point != other.point:
            return False
        return all(abs(self.winding.get(k, 0) - other.winding.get(k, 0)) < 1e-6
                   for k in set(self.winding) | set(other.winding))

    def path_class(self):
        """The homotopy class (sheets.PathClass) of the germ's path followed by the principal path back, for the
        Appell F1 arrangement: a word in pi_1 of the complement; ``.local`` certifies the principal sheet of F
        (UnsupportedDomainError for other arrangements; see wolfsymb.hypergeom.sheets)."""
        from .sheets import germ_class
        return germ_class(self)

    def same_sheet(self, other: "MultiGerm"):
        """Decide whether two germs at the same point are the same germ of F (sheets.SheetDecision): "same" when
        their paths differ by a loop that fixes F (homotopic, or local at the origin; exact, F1 arrangement),
        "different" when the certified germ vectors are disjoint, else "undecided"."""
        from .sheets import compare_germs
        return compare_germs(self, other)

    def __repr__(self):
        return f"MultiGerm({self.series.name or 'Horn'} at {self.point}: {self.value}, winding={self.winding})"


def _transport_vector(ns: NumericSystem, path, data, digits):
    """Y(end) = T(path) Y0 with T certified to dT digits (column-relative) and Y0 = data(dS); both refined by the
    measured loss when F = Y_0 is not yet accurate to ``digits`` (cancellation in T Y0 or poor conditioning).
    Returns (Y, core result of the last transport, digits of F reached)."""
    dT, dS = digits + 5, _series_digits(digits)
    for attempt in range(5):
        r = ns.transport(path, None, dT)
        T = BallMatrix.from_core(r)
        Y0 = data(dS)
        Y = (T @ BallMatrix(len(Y0), 1, Y0)).column(0)
        acc = Y[0].accuracy_digits()
        if acc >= digits or Y[0].radius == 0:
            break
        loss = int(digits - acc) + 10 if math.isfinite(acc) else digits
        dT += loss
        dS += loss
    return Y, r, acc


def _germ_from_path(H, vals, ns: NumericSystem, path, digits, trace) -> MultiGerm:
    start = path[0]
    if ns.on_locus(start):
        raise UnsupportedDomainError("the series start point lies on the singular locus")
    trace = list(trace) + [f"series at {start}: theta-vector over {ns.S.basis} (certified tail bound)"]
    if len(path) == 1:
        Y = series_vector(H, start, _series_digits(digits), vals)
    else:
        Y, r, acc = _transport_vector(ns, path, lambda dS: series_vector(H, start, dS, vals), digits)
        md = [m for m in r["min_distance"] if m != float("inf")]
        trace.append(f"transport along {len(path) - 1} segment(s): {r['steps']} Taylor steps, <= {r['terms']} terms, "
                     f"{r['prec']} bits" + (f", closest approach to the singular locus {min(md):.3g}" if md else ""))
        if acc < digits:
            trace.append(f"W_NEAR_SINGULAR: only {acc:.1f} digits reached (cancellation along the path)")
    wind = winding_numbers(ns.locus, ns.variables, path)
    w = {api.to_text(f): v for f, v in zip(ns.locus, wind)}
    return MultiGerm(H, vals, path[-1], Y, list(path), w, digits, list(ns.S.basis), trace=trace)


def _principal_path(H, vals, ns: NumericSystem, z) -> list:
    radii = _series_radius(H, vals)
    s = _start_scale(z, radii)
    zero = tuple(QQi(0) for _ in z)
    if s == 1:
        return [z]
    # the radial path must not meet the locus at a parameter in (0, 1]
    for t, rad in ns.segment_roots(zero, z):
        if abs(t) <= rad + 1e-30:
            continue    # components through the origin
        if t.real > 0 and t.real <= 1 + rad and abs(t.imag) <= rad:
            raise BranchRequired(
                f"the radial path to {z} meets the singular locus at s = {t.real:.6g} (the point is on a cut of "
                "the principal sheet): give an explicit path (multi_continue) that fixes the side")
        if abs(t.imag) <= rad and t.real > 0 and t.real <= 1 + 1e-12:
            raise BranchRequired("the radial path touches the singular locus")
    return [_scale(z, s), z]


def multi_germ(H: HornSeries, point, digits: int = 30, values=None) -> MultiGerm:
    """The principal germ at ``point`` (radial continuation of the series)."""
    vals = _values(H, values)
    ns = numeric_system(H, vals)
    z = _point(point, H.d)
    comps = ns.on_locus(z)
    if comps:
        return _restricted_germ(H, vals, ns, z, comps, digits)
    path = _principal_path(H, vals, ns, z)
    return _germ_from_path(H, vals, ns, path, digits, ["principal (radial) path from the origin"])


def multi_continue(germ_or_H, path, digits: int | None = None, values=None) -> MultiGerm:
    """Continue a germ (or the series of H from its principal germ at path[0]) along the exact polygon ``path``
    (a list of points; path[0] must be the germ's point). Values are recomputed along the whole path."""
    if isinstance(germ_or_H, MultiGerm):
        g = germ_or_H
        H, vals = g.series, g.values
        digits = digits or g.digits
        pts = [_point(p, H.d) for p in path]
        if pts[0] != g.point:
            raise UnsupportedDomainError(f"the path starts at {pts[0]}, the germ is at {g.point}")
        if g.restricted is not None:
            raise UnsupportedDomainError("continuation off a restricted germ (a point on the singular locus) "
                                         "is not supported")
        full = g.path + pts[1:]
        ns = numeric_system(H, vals)
        if len(full) > 1 and ns.on_locus(full[-1]):
            # the path ends on the singular locus: the limit along its last segment (locus.py)
            from .locus import limit_along_path
            return limit_along_path(H, vals, ns, full, digits, g.trace + [f"continued along {pts}"])
        return _germ_from_path(H, vals, ns, full, digits, g.trace + [f"continued along {pts}"])
    H = germ_or_H
    vals = _values(H, values)
    digits = digits or 30
    pts = [_point(p, H.d) for p in path]
    g0 = multi_germ(H, pts[0], digits, vals)
    return multi_continue(g0, pts, digits)


def multi_eval(H: HornSeries, point, digits: int = 30, values=None, path=None) -> HyperResult:
    """The certified value F(point) as a HyperResult (principal sheet, or along ``path`` from the principal germ
    at path[0]; ``point`` is then ignored); ``result.germ`` is the MultiGerm, ``result.ball`` its exact CBall.
    ``values`` gives parameter values (a dict {name or symbol: number}) that override those stored in H."""
    if path is not None:
        g = multi_continue(H, path, digits, values)
        sheet = "path"
    else:
        g = multi_germ(H, point, digits, values)
        sheet = "principal"
    plan = EvalPlan(steps=list(g.trace), precision_digits=digits)
    res = HyperResult(value=g.value.ball(), trust=g.trust, plan=plan, digits=digits, sheet=sheet, path=g.path)
    res.germ = g
    res.ball = g.value
    return res


# ============================================================================================== points on the locus


def _restricted_germ(H, vals, ns: NumericSystem, z, comps, digits) -> MultiGerm:
    """F at a point of a component through the origin, by the restricted system along that line."""
    zs = ns.variables
    d = len(zs)
    zero0 = {v: number(0) for v in zs}
    if all(together(substitute(c, zero0)) != 0 for c in comps):
        # components not through the origin: the limit along the radial path (locus.py)
        from .locus import principal_limit_germ
        return principal_limit_germ(H, vals, ns, z, comps, digits)
    if d != 2:
        raise NoCertifiedMethod("values on the singular locus: only two-variable systems are supported")
    if len(comps) > 1:
        raise NoCertifiedMethod(f"the point lies on several components {[api.to_text(c) for c in comps]}: a "
                                "normal-crossing limit is not implemented")
    f = comps[0]
    zero = {v: number(0) for v in zs}
    if together(substitute(f, zero)) != 0:
        raise NoCertifiedMethod(f"the point lies on the component {api.to_text(f)} = 0, which does not pass through "
                                "the origin: its value needs a local Frobenius analysis (not implemented)")
    cs = api.coefficients(api.expand(f), list(zs))
    if any(sum(int(k) for k in key) != 1 for key in cs):
        raise NoCertifiedMethod("only linear components through the origin are supported")
    al = [cs.get(tuple(1 if j == i else 0 for j in range(d)), number(0)) for i in range(d)]
    w = (al[1], -al[0])                      # direction of the line
    nvec = (number(1), number(0)) if al[0] != 0 else (number(0), number(1))
    u, v = api.symbols("uRestrict vRestrict")
    sub = {zs[i]: w[i] * u + nvec[i] * v for i in range(d)}
    S = ns.S
    r = S.rank
    Au, Res = [], []
    for a in range(r):
        rowu, rowr = [], []
        for b in range(r):
            eu = together(substitute(sum((S.A[i][a][b] * w[i] for i in range(d)), number(0)), sub))
            nu, du = api.fraction(eu)
            if together(substitute(du, {v: 0})) == 0:
                raise NoCertifiedMethod("the restricted connection has a pole along the line")
            rowu.append(together(substitute(nu, {v: 0}) / substitute(du, {v: 0})))
            ev = together(v * substitute(sum((S.A[i][a][b] * nvec[i] for i in range(d)), number(0)), sub))
            nv, dv = api.fraction(ev)
            if together(substitute(dv, {v: 0})) == 0:
                raise NoCertifiedMethod("the connection has a higher-order pole along the line")
            rowr.append(together(substitute(nv, {v: 0}) / substitute(dv, {v: 0})))
        Au.append(rowu)
        Res.append(rowr)
    S1 = PfaffianSystem.from_matrices([Au], (u,), basis=S.basis)
    ns1 = NumericSystem(S1)
    # the parameter u of the target (z = u w)
    k = 0 if w[0] != 0 else 1
    ut = _need_qqi(together(z[k].expr() / w[k]))
    wq = [_need_qqi(c) for c in w]
    radii = _series_radius(H, vals)
    s = _start_scale(tuple(ut * c for c in wq), radii)
    u0 = ut * s
    start = tuple(u0 * c for c in wq)
    trace = [f"the point lies on the component {api.to_text(f)} = 0 (through the origin): restricted system along "
             f"z = u * {[api.to_text(c) for c in w]}", f"series at {start}"]
    if u0 != ut:
        for t, rad in ns1.segment_roots((QQi(0),), (ut,)):
            if abs(t) <= rad + 1e-30:
                continue
            if abs(t.imag) <= rad and 0 < t.real <= 1 + rad:
                raise BranchRequired(f"the radial path along the line meets the singular locus at s = {t.real:.6g}")
        Y, rr, _ = _transport_vector(ns1, [(u0,), (ut,)], lambda dS: series_vector(H, start, dS, vals), digits)
        trace.append(f"restricted transport u: {u0} -> {ut} ({rr['steps']} steps, {rr['prec']} bits)")
    else:
        Y = series_vector(H, start, _series_digits(digits), vals)
    # residue condition R Y = 0 at the target (the analytic germ)
    Rn = [[together(substitute(e, {u: ut.expr()})) for e in row] for row in Res]
    ok = True
    for row in Rn:
        acc = CBall(0)
        for e, y in zip(row, Y):
            q = qqi(e)
            if q is None:
                ok = None
                break
            acc = acc + y * CBall.exact(q)
        if ok is None:
            break
        if not acc.contains_zero():
            ok = False
    if ok is False:
        raise UnsupportedDomainError("the continued germ is not analytic along the component (R Y != 0)")
    trace.append("residue condition R Y = 0 holds (balls contain 0)" if ok else
                 "residue condition not checked (non-rational residue entries)")
    g = MultiGerm(H, vals, z, Y, [start, z], {}, digits, list(S.basis), trace=trace, restricted=f)
    return g


# ============================================================================================== monodromy and paths


@dataclass
class MultiMonodromy:
    """The transport matrix M of a closed path (Y(end) = M Y(start)), the winding vector, and F before/after."""

    matrix: BallMatrix
    winding: dict
    base: tuple
    before: CBall | None = None
    after: CBall | None = None
    word: object = None        # sheets.PathClass of the loop (F1 arrangement), else None

    def __repr__(self):
        w = f", word={self.word}" if self.word is not None else ""
        return f"MultiMonodromy(base={self.base}, winding={self.winding}{w}, F: {self.before} -> {self.after})"


def multi_transport(H: HornSeries, path, digits: int = 30, values=None) -> BallMatrix:
    """The certified transport matrix T(path) (Y(end) = T Y(start)) of the Pfaffian system of H."""
    vals = _values(H, values)
    ns = numeric_system(H, vals)
    pts = [_point(p, H.d) for p in path]
    return BallMatrix.from_core(ns.transport(pts, None, digits))


def multi_monodromy(H: HornSeries, loop, digits: int = 30, values=None, germ: MultiGerm | None = None):
    """The monodromy of the closed exact polygon ``loop``: M = T(loop) and, with the principal germ at the base
    point (or ``germ``), F before and after the loop."""
    vals = _values(H, values)
    ns = numeric_system(H, vals)
    pts = [_point(p, H.d) for p in loop]
    if pts[0] != pts[-1]:
        raise UnsupportedDomainError("monodromy: the path must be closed")
    M = BallMatrix.from_core(ns.transport(pts, None, digits))
    wind = winding_numbers(ns.locus, ns.variables, pts)
    w = {api.to_text(f): v for f, v in zip(ns.locus, wind)}
    g = germ or multi_germ(H, pts[0], digits, vals)
    after = sum((M[0, j] * g.Y[j] for j in range(M.cols)), CBall(0))
    word = None
    from .sheets import is_f1_arrangement, loop_class
    if is_f1_arrangement(ns.locus, ns.variables):
        word = loop_class(pts)
    return MultiMonodromy(M, w, pts[0], g.value, after, word)


def multi_path(*points) -> list:
    """An exact polygon from points (tuples of numbers)."""
    return [tuple(_need_qqi(c) for c in p) for p in points]


def multi_loop(base, coordinate: int, around, radius=None, vertices: int = 16, orientation: str = "ccw") -> list:
    """A lasso in one coordinate: the other coordinates stay at ``base``; coordinate ``coordinate`` goes from its
    base value to the circle around ``around`` (of ``radius``), once around, and back (ContinuationPath.loop)."""
    b = tuple(_need_qqi(c) for c in base)
    cp = ContinuationPath.loop(around, b[coordinate], radius=radius, vertices=vertices, orientation=orientation)
    out = []
    for q in cp.points:
        p = list(b)
        p[coordinate] = q
        out.append(tuple(p))
    return out
