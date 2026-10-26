"""Mellin–Barnes representations with pole families and residue bookkeeping; divergent pFq (HG4; HGE-1 §1, §8.4).

An MB integral is

    I = prefactor * (1/(2 pi i)) * int_C  prod_i Gamma(c_i + e_i s) / prod_j Gamma(d_j + f_j s) * X^s  ds

(e_i, f_j = +-1; X^s = exp(s log X), principal log X) along a contour C that separates the LEFT pole families
(the poles s = -c_i - k of the factors Gamma(c_i + s)) from the RIGHT ones (s = c_i + k of Gamma(c_i - s)),
k = 0, 1, 2, ... For pFq (DLMF 16.5.1):

    pFq(a; b; z) = prod Gamma(b)/prod Gamma(a) (1/(2 pi i)) int prod Gamma(a_i + s) Gamma(-s) / prod Gamma(b_j + s)
                   (-z)^s ds,

left families s = -a_i - k, right family s = k, X = -z. On a vertical line Re s = c the integrand decays like
exp(-(p - q + 1) pi |t|/2 + |ph X| |t|): the integral converges for |ph(-z)| < (p - q + 1) pi/2 (p >= q; for p < q
the loop contour of DLMF 16.5.1 is needed and the representation here is only symbolic).

Bookkeeping (``MBRepresentation``): ``pole_families()`` with their sides, ``poles(side, kmax)`` merging coincident
poles of several factors into one pole of higher order (colliding families: double poles give derivatives,
log X and polygammas), ``pinches()`` (a left and a right family meeting: no separating contour exists),
``strip()`` (the straight contours Re s = c that separate the families), ``residue(pole)`` (exact, by the
Laurent series of the whole integrand at the pole: the series engine expands Gamma at its poles and X^delta =
exp(delta log X)), ``residue_series(side, n)`` (closing to the left gives +sum of the left residues, to the right
-sum of the right ones), ``deform(c_new)`` (any contour move: I_old = I_new + sum_P ([P left of old] - [P left of
new]) Res P — a move with missing residues is never produced), ``integrate(digits)`` (the integral along the
vertical line by Arb's certified quadrature on [-T, T] plus an estimated tail: trust "numerically_crosschecked"),
``white_zone(z)`` (z where neither residue expansion converges: |z| = 1 for q+1Fq; the value then comes from
holonomic path transport, hypergeom.germ).

Divergent pFq (p > q + 1): the series has radius 0 and no canonical value. ``hyper_divergent`` gives a value only
with a stated prescription: ``summation="mb"`` (the MB integral above with principal (-z)^s; for p = q + 2 it equals
the sum of the convergent left residue series; 2F0(a, b; ; z) = (-1/z)^a U(a, 1 + a - b, -1/z), certified by Arb's
U; 3F1 by the left series (q+1)F(p-1)(...; (-1)^(p+q+1)/z) with Arb's pFq), or ``summation="borel"`` (Borel–Laplace
along a ray: int_0^(oo e^(i theta)) e^(-u) pF(q+1)(a; b, 1; z u) du, p = q + 2, mpmath, heuristic). On the Stokes
line ph z = 0 (the positive real axis) the two lateral sums differ; a side must be given. ``hyper_formal_series``
returns the formal asymptotic series object (coefficients, optimal truncation, Stokes line).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from fractions import Fraction

from .. import _core, api
from ..api import Expr, I, number, pi
from ..errors import (BranchRequired, NoCertifiedMethod, NumericalPrecisionError, UnsupportedDomainError)
from .continuation import CBall, _as_expr, _int_value, _is0, _simp, hyper_spec, qqi

__all__ = ["GammaFactor", "PoleFamily", "MBPole", "MBResidue", "MBRepresentation", "MBDeformation",
           "hyper_mb_representation", "hyper_mb_residues", "hyper_mb_deform", "hyper_mb_value", "hyper_divergent",
           "hyper_formal_series", "FormalSeries", "DivergentValue"]


# ============================================================================================== data


@dataclass(frozen=True)
class GammaFactor:
    """Gamma(c + e s), e = +1 (left poles s = -c - k) or -1 (right poles s = c + k)."""

    c: Expr
    e: int

    def at(self, s) -> Expr:
        return api.gamma(_simp(self.c + self.e * _as_expr(s)))

    def __repr__(self):
        return f"Gamma({self.c} {'+' if self.e > 0 else '-'} s)"


@dataclass(frozen=True)
class PoleFamily:
    """The poles start + direction*k (k = 0, 1, ...) of one numerator Gamma factor; side "left" (direction -1) or
    "right" (direction +1)."""

    factor: GammaFactor
    side: str

    @property
    def start(self) -> Expr:
        return _simp(-self.factor.c) if self.factor.e > 0 else _simp(self.factor.c)

    def pole(self, k: int) -> Expr:
        return _simp(self.start - k) if self.side == "left" else _simp(self.start + k)

    def __repr__(self):
        sign = "-" if self.side == "left" else "+"
        return f"PoleFamily({self.side}: s = {self.start} {sign} k, from {self.factor!r})"


@dataclass
class MBPole:
    """A pole: position, order (number of coincident numerator poles minus denominator zeros there), the families
    meeting there, its side ("left", "right" or "pinch" when families of both sides meet)."""

    s: Expr
    order: int
    families: list
    side: str

    def __repr__(self):
        return f"MBPole(s = {self.s}, order {self.order}, {self.side})"


@dataclass
class MBResidue:
    pole: MBPole
    value: Expr          # the residue of the full integrand (prefactor included), exact

    def __repr__(self):
        return f"MBResidue({self.pole!r}: {self.value})"


def _num(e) -> complex:
    q = qqi(e)
    if q is not None:
        return complex(q)
    b = api.evaluate(_as_expr(e), backend="arb", digits=20)
    return complex(b)


def _re(e) -> float:
    return _num(e).real


def _real_fraction(x) -> Fraction:
    if isinstance(x, (int, Fraction)):
        return Fraction(x)
    if isinstance(x, float):
        return Fraction(x).limit_denominator(1 << 20)
    q = qqi(_as_expr(x))
    if q is None or q.im != 0:
        raise UnsupportedDomainError(f"a contour Re s = c needs a real rational c, got {x}")
    return q.re


def _eq(x, y) -> bool:
    return _is0(_simp(_as_expr(x) - _as_expr(y)))


# ============================================================================================== representation


class MBRepresentation:
    """An MB integral (see the module docstring). ``contour``: a real number c (the line Re s = c) or None (the
    separating contour: every left pole on its left, every right pole on its right; may be indented)."""

    def __init__(self, num, den, X, prefactor=1, contour=None, variable=None, origin: str = "", p_q=None):
        self.num = [f if isinstance(f, GammaFactor) else GammaFactor(_as_expr(f[0]), int(f[1])) for f in num]
        self.den = [f if isinstance(f, GammaFactor) else GammaFactor(_as_expr(f[0]), int(f[1])) for f in den]
        self.X = _as_expr(X)
        self.prefactor = _as_expr(prefactor)
        self.contour = None if contour is None else _real_fraction(contour)
        self.s = variable if variable is not None else api.symbol("s")
        self.origin = origin
        self.p_q = p_q

    # ---- the integrand
    def integrand(self, s=None) -> Expr:
        s = self.s if s is None else _as_expr(s)
        e = self.prefactor
        for f in self.num:
            e = e * f.at(s)
        for f in self.den:
            e = e / f.at(s)
        return e * self.X ** s

    def decay_rate(self) -> float:
        """kappa with |integrand(c + i t)| ~ |t|^sigma exp(-kappa |t|) on vertical lines: (#num - #den) pi/2 - |ph X|."""
        kappa = (len(self.num) - len(self.den)) * math.pi / 2
        xv = _num(self.X)
        if xv != 0:
            kappa -= abs(math.atan2(xv.imag, xv.real))
        return kappa

    def converges(self) -> bool:
        """The vertical-line integral converges absolutely (numeric X): decay_rate() > 0."""
        return self.decay_rate() > 0

    # ---- poles
    def pole_families(self) -> list:
        return [PoleFamily(f, "left" if f.e > 0 else "right") for f in self.num]

    def _order_at(self, s0) -> tuple:
        """(order, families) at the exact point s0: numerator Gamma poles minus denominator Gamma poles."""
        fams, order = [], 0
        for fam in self.pole_families():
            k = _int_value(_simp((fam.start - s0) if fam.side == "left" else (s0 - fam.start)))
            if k is not None and k >= 0:
                fams.append(fam)
                order += 1
        for f in self.den:
            arg = _int_value(_simp(f.c + f.e * s0))
            if arg is not None and arg <= 0:
                order -= 1
        return order, fams

    def poles(self, side: str = "left", kmax: int = 10) -> list:
        """The poles of the given side's families with k < kmax, coincident ones merged (order = multiplicity),
        sorted by distance from the contour; zero-order points (cancelled by a denominator) omitted."""
        seen, out = [], []
        for fam in self.pole_families():
            if fam.side != side:
                continue
            for k in range(kmax):
                s0 = fam.pole(k)
                if any(_eq(s0, t) for t in seen):
                    continue
                seen.append(s0)
                order, fams = self._order_at(s0)
                if order <= 0:
                    continue
                sides = {f.side for f in fams}
                out.append(MBPole(s0, order, fams, "pinch" if len(sides) > 1 else side))
        out.sort(key=lambda P: -_re(P.s) if side == "left" else _re(P.s))
        return out

    def pinches(self, kmax: int = 50) -> list:
        """Points where a left and a right family meet (no contour separates them: e.g. a terminating pFq)."""
        return [P for P in self.poles("left", kmax) if P.side == "pinch"]

    def strip(self):
        """(lo, hi): the straight contours Re s = c with lo < c < hi separate the families (lo = max Re of the left
        starts, hi = min Re of the right starts); None when lo >= hi (an indented contour is needed: see deform)."""
        lefts = [_re(f.start) for f in self.pole_families() if f.side == "left"]
        rights = [_re(f.start) for f in self.pole_families() if f.side == "right"]
        lo = max(lefts) if lefts else -math.inf
        hi = min(rights) if rights else math.inf
        return (lo, hi) if lo < hi else None

    # ---- residues
    def residue(self, pole) -> MBResidue:
        """The exact residue of the integrand at a pole (an MBPole or a point): the coefficient of delta^-1 of the
        Laurent series of the whole integrand at s0 + delta (Gamma jets at their poles, X^delta = exp(delta log X))."""
        if not isinstance(pole, MBPole):
            s0 = _as_expr(pole)
            order, fams = self._order_at(s0)
            pole = MBPole(s0, order, fams, "left")
        if pole.order <= 0:
            return MBResidue(pole, number(0))
        d = api.symbol("mbDelta")
        e = self.integrand(_simp(pole.s + d))
        S = api.series(e, d, 0, 0)
        return MBResidue(pole, _simp(S.coefficient(-1)))

    def residue_series(self, side: str = "left", n: int = 10) -> list:
        """Residues of the first n poles on a side (merged at collisions). Closing the contour to the left:
        I = +sum of the left residues; to the right: I = -sum of the right residues (when the arcs vanish)."""
        return [self.residue(P) for P in self.poles(side, n)][:n]

    def _left_of_contour(self, P: MBPole, contour) -> bool:
        if contour is None:
            if P.side == "pinch":
                raise UnsupportedDomainError(f"the left and right pole families pinch at s = {P.s}: no contour separates "
                                             "them (the integral is not defined there)")
            return P.side == "left"
        r = _re(P.s)
        if abs(r - float(contour)) < 1e-30 and _eq(api.re(P.s), _as_expr(contour)):
            raise UnsupportedDomainError(f"the pole s = {P.s} lies on the contour Re s = {contour}")
        return r < float(contour)

    def deform(self, to, kmax: int = 60) -> "MBDeformation":
        """Move the contour to the line Re s = ``to`` (or to the separating contour, to=None), adding the residues of
        every crossed pole: value(old) = integral(new) + sum_P ([P left of old] - [P left of new]) Res(P).
        Only finitely many poles may be crossed (kmax per family bounds the search)."""
        new = None if to is None else _real_fraction(to)
        terms = []
        for side in ("left", "right"):
            for P in self.poles(side, kmax):
                w = int(self._left_of_contour(P, self.contour)) - int(self._left_of_contour(P, new))
                if w:
                    terms.append((w, self.residue(P)))
        moved = MBRepresentation(self.num, self.den, self.X, self.prefactor, new, self.s, self.origin, self.p_q)
        return MBDeformation(self, moved, terms)

    # ---- numerics
    def integrate(self, digits: int = 20, T=None):
        """(value, tail_estimate): (1/(2 pi i)) int over Re s = c of the integrand (numeric X) by Arb's certified
        Gauss-Legendre quadrature on |Im s| <= T and an estimate of the tails (|integrand| exp(-kappa |t|)/kappa
        at |t| = T). The contour must be a straight line (deform first); trust: numerically_crosschecked."""
        if self.contour is None:
            st = self.strip()
            if st is None:
                raise UnsupportedDomainError("no straight separating contour: deform to a line Re s = c first")
            lo, hi = st
            c = Fraction((lo + hi) / 2).limit_denominator(64) if math.isfinite(lo) and math.isfinite(hi) else \
                Fraction(lo + 1 if math.isfinite(lo) else hi - 1).limit_denominator(64)
        else:
            c = self.contour
        kappa = self.decay_rate()
        if kappa <= 0:
            raise NoCertifiedMethod("the MB integral does not converge on a vertical line here (|ph X| >= decay)")
        from ..integration import integrate_numeric
        t = api.symbol("mbT")
        ce = api.rational(c.numerator, c.denominator)
        f = self.integrand(ce + I * t) / (2 * pi)
        if T is None:
            T = 8
            while True:
                mag = abs(_num(api.substitute(f, {t: number(T)}))) + abs(_num(api.substitute(f, {t: number(-T)})))
                if mag / kappa < 10.0 ** (-digits - 4) or T > 4000:
                    break
                T *= 2
        tail = (abs(_num(api.substitute(f, {t: number(T)}))) + abs(_num(api.substitute(f, {t: number(-T)})))) / kappa
        # split [-T, T] into unit-ish pieces for the integrator
        pieces = max(4, int(T // 4))
        edges = [Fraction(-T) + Fraction(2 * T * i, pieces) for i in range(pieces + 1)]
        tot = None
        for lo, hi in zip(edges, edges[1:]):
            b = integrate_numeric(f, t, api.rational(lo.numerator, lo.denominator),
                                  api.rational(hi.numerator, hi.denominator), digits=digits + 5)
            tot = _cb(b) if tot is None else tot + _cb(b)
        return tot, tail

    def white_zone(self, z) -> bool:
        """True when neither residue expansion converges at z (|z| = 1 for q+1Fq): use path transport there."""
        if self.p_q is None:
            raise UnsupportedDomainError("white_zone is defined for pFq representations")
        p, q = self.p_q
        if p != q + 1:
            return False
        zq = qqi(_as_expr(z))
        az = abs(complex(zq)) if zq is not None else abs(_num(z))
        return abs(az - 1) < 1e-15 if zq is None else zq.abs2() == 1

    def explain(self) -> str:
        lines = [f"MB integral{(' of ' + self.origin) if self.origin else ''}: {self.prefactor} * (1/(2 pi i)) int "
                 f"{' '.join(map(repr, self.num))} / ({' '.join(map(repr, self.den)) or '1'}) ({self.X})^s ds",
                 "contour: " + ("the separating contour" if self.contour is None else f"Re s = {self.contour}")]
        st = self.strip()
        lines.append(f"straight separating contours: {st[0]:.6g} < Re s < {st[1]:.6g}" if st else
                     "no straight separating contour (an indented contour, or deform with residues)")
        for fam in self.pole_families():
            lines.append(repr(fam))
        try:
            kap = self.decay_rate()
            lines.append(f"decay on vertical lines: exp(-{kap:.6g} |Im s|)" + ("" if kap > 0 else " (does not converge)"))
        except Exception:  # noqa: BLE001 - symbolic X
            lines.append("convergence: |ph X| < (#num - #den) pi/2")
        return "\n".join(lines)

    def __repr__(self):
        return f"MBRepresentation({self.origin or 'integral'}, contour={self.contour})"


@dataclass
class MBDeformation:
    """original = moved.integral + sum(weight * residue)."""

    original: MBRepresentation
    moved: MBRepresentation
    residues: list = field(default_factory=list)    # (weight, MBResidue)

    def residue_sum(self) -> Expr:
        return api.add(*[w * r.value for w, r in self.residues]) if self.residues else number(0)

    def value(self, digits: int = 20):
        """Numeric value of the original integral: the moved integral (quadrature) plus the crossed residues."""
        I_new, tail = self.moved.integrate(digits)
        res = _cb(api.evaluate(self.residue_sum(), backend="arb", digits=digits + 5)) if self.residues else None
        return (I_new + res if res is not None else I_new), tail

    def explain(self) -> str:
        lines = [f"contour {self.original.contour if self.original.contour is not None else 'separating'} -> "
                 f"{self.moved.contour if self.moved.contour is not None else 'separating'}"]
        for w, r in self.residues:
            lines.append(f"{'+' if w > 0 else '-'} Res at s = {r.pole.s} (order {r.pole.order}): {r.value}")
        return "\n".join(lines)


# ============================================================================================== pFq


def hyper_mb_representation(F, z=None) -> MBRepresentation:
    """The Mellin–Barnes representation of pFq(a; b; z) (DLMF 16.5.1): prefactor prod Gamma(b)/prod Gamma(a), numerator
    Gamma(a_i + s) (left families s = -a_i - k) and Gamma(-s) (right family s = k), denominator Gamma(b_j + s), X = -z
    with the principal branch of (-z)^s. Regularized heads drop the prod Gamma(b) factor."""
    spec = hyper_spec(F, z=z)
    if spec.kind != "pfq":
        if spec.kind == "u":   # U(a, b, x) = x^(-a) (1/2 pi i) int G(a+s) G(1+a-b+s) G(-s)/(G(a) G(1+a-b)) x^(-s) ds
            a, b = spec.a[0], spec.b[0]
            x = spec.z
            return MBRepresentation([(a, 1), (1 + a - b, 1), (0, -1)], [], 1 / x,
                                    x ** (-a) / (api.gamma(a) * api.gamma(1 + a - b)), None, None,
                                    origin=f"U({a}, {b}, {x}) (DLMF 13.4.18)", p_q=(2, 0))
        raise UnsupportedDomainError("hyper_mb_representation: a pFq or U head")
    zz = spec.z if z is None else _as_expr(z)
    if zz is None:
        zz = api.symbol("z")
    pre = number(1)
    for x in spec.a:
        pre = pre / api.gamma(x)
    if not spec.regularized:
        for x in spec.b:
            pre = pre * api.gamma(x)
    num = [GammaFactor(_as_expr(x), 1) for x in spec.a] + [GammaFactor(number(0), -1)]
    den = [GammaFactor(_as_expr(x), 1) for x in spec.b]
    return MBRepresentation(num, den, -zz, pre, None, None, origin=spec.name().replace("z)", f"{zz})"),
                            p_q=(spec.p, spec.q))


def hyper_mb_residues(F, side: str = "left", n: int = 10, z=None) -> list:
    """The first n residues (exact, merged at colliding poles) of the MB representation of F on a side."""
    rep = F if isinstance(F, MBRepresentation) else hyper_mb_representation(F, z=z)
    return rep.residue_series(side, n)


def hyper_mb_deform(F, to, z=None, kmax: int = 60) -> MBDeformation:
    """Move the contour of the MB representation of F (or an MBRepresentation) to Re s = ``to``, adding every crossed
    residue (double poles give log X and polygamma terms)."""
    rep = F if isinstance(F, MBRepresentation) else hyper_mb_representation(F, z=z)
    return rep.deform(to, kmax)


def _cb(ball) -> CBall:
    """An api Ball as a CBall (exact decimal midpoints, radius on both parts)."""
    if isinstance(ball, CBall):
        return ball
    rad = Fraction(ball.radius) if ball.radius else Fraction(0)
    im = ball.imag if ball.imag not in (None, "") else "0"
    return CBall(Fraction(ball.real), Fraction(im), rad + _ulp(ball.real), rad + _ulp(im))


def _ulp(text: str) -> Fraction:
    """One unit in the last printed digit of a decimal string (the rounding of the Ball's midpoint)."""
    t = text.strip().lstrip("+-")
    if t in ("0", ""):
        return Fraction(0)
    mant, _, exp = t.lower().partition("e")
    e = int(exp) if exp else 0
    frac = mant.split(".")[1] if "." in mant else ""
    return Fraction(1, 10 ** len(frac)) * Fraction(10) ** e


def _sum_residues(rep: MBRepresentation, side: str, digits: int, nmax: int = 400):
    """Numeric sum of a residue series: exact residues, terms added until three successive ones are below
    10^-(digits+3) of the running sum, the partial sum evaluated by Arb (a certified enclosure of the PARTIAL sum;
    the tail is only estimated: geometric decay of the last terms). Returns (CBall, poles used)."""
    poles = rep.poles(side, nmax)
    exprs, small, total = [], 0, 0j
    for P in poles:
        r = rep.residue(P).value
        exprs.append(r)
        v = complex(api.evaluate(r, backend="arb", digits=15))
        total += v
        if abs(v) <= 10.0 ** (-digits - 3) * max(1e-300, abs(total)):
            small += 1
            if small >= 3:
                break
        else:
            small = 0
    if not exprs:
        return CBall(0), 0
    val = _cb(api.evaluate(api.add(*exprs), backend="arb", digits=digits + 5))
    return (-val if side == "right" else val), len(exprs)


def hyper_mb_value(F, z=None, digits: int = 20, method: str = "auto"):
    """The value of F through its MB representation: the residue series that converges at z (right: |z| < 1 for
    q+1Fq, all z for p <= q; left: |z| > 1 for q+1Fq, all z != 0 for p >= q + 2), with exact residues at colliding
    poles; in the white zone (|z| = 1 for q+1Fq) the holonomic path transport (hypergeom.germ). ``method``: "auto",
    "left", "right", "integral" (quadrature on a vertical line). Returns (value, how)."""
    rep = F if isinstance(F, MBRepresentation) else hyper_mb_representation(F, z=z)
    p, q = rep.p_q if rep.p_q else (None, None)
    zz = _as_expr(-rep.X)
    if method == "integral":
        v, tail = rep.integrate(digits)
        return v, f"vertical-line quadrature (tail estimate {tail:.2e})"
    if method == "auto":
        if p is None:
            method = "left"
        elif rep.white_zone(zz):
            from .germ import hyper_germ
            spec = hyper_spec(F, z=z) if not isinstance(F, MBRepresentation) else None
            if spec is None:
                raise UnsupportedDomainError("white zone: pass the head to use path transport")
            return hyper_germ(spec, at=zz, digits=digits).value, "white zone |z| = 1: holonomic path transport"
        else:
            az = abs(_num(zz))
            if p <= q or (p == q + 1 and az < 1):
                method = "right"
            else:
                method = "left"
    v, used = _sum_residues(rep, method, digits)
    return v, f"{method} residue series ({used} poles, colliding ones merged; heuristic tail)"


# ============================================================================================== divergent pFq


@dataclass
class FormalSeries:
    """The formal (divergent) series sum c_n z^n of pFq with p > q + 1: ``coefficient(n)`` exact, ``optimal_terms(z)``
    (the index of the smallest term, the classical optimal truncation), ``stokes_lines`` (directions ph z where the
    Borel transform has its singularity: ph z = 0 for p = q + 2), no value without a summation prescription."""

    spec: object
    stokes_lines: list

    def coefficient(self, n: int) -> Expr:
        c = number(1)
        for k in range(n):
            for x in self.spec.a:
                c = c * (x + k)
            for x in self.spec.b:
                c = c / (x + k)
            c = c / (k + 1)
        return _simp(c)

    def truncated(self, n: int, z) -> Expr:
        return api.add(*[self.coefficient(k) * _as_expr(z) ** k for k in range(n)])

    def optimal_terms(self, z, nmax: int = 2000) -> int:
        import mpmath
        zv = _num(z)
        best, arg, t = None, 0, mpmath.mpf(1)
        a = [_num(x) for x in self.spec.a]
        b = [_num(x) for x in self.spec.b]
        for k in range(nmax):
            if best is None or abs(t) < best:
                best, arg = abs(t), k
            r = mpmath.mpc(zv) / (k + 1)
            for x in a:
                r *= (x + k)
            for x in b:
                r /= (x + k)
            t *= r
            if abs(t) > 1e6 * best and k > arg + 5:
                break
        return arg

    def __repr__(self):
        return f"FormalSeries({self.spec.name()}: divergent, Stokes lines ph z = {self.stokes_lines})"


def hyper_formal_series(F) -> FormalSeries:
    spec = hyper_spec(F)
    if spec.kind != "pfq" or spec.p <= spec.q + 1:
        raise UnsupportedDomainError("hyper_formal_series is for divergent pFq (p > q + 1)")
    return FormalSeries(spec, [0.0])


@dataclass
class DivergentValue:
    """A value of a divergent pFq under a stated summation: ``value`` (a Ball), ``summation`` ("mb" / "borel"),
    ``sector`` (the directions where this prescription is analytic), ``trust``, ``how``."""

    value: object        # CBall
    summation: str
    sector: str
    trust: str
    how: str

    def __repr__(self):
        return f"DivergentValue({self.value}, {self.summation}, {self.trust})"


def hyper_divergent(F, z=None, summation=None, direction=None, digits: int = 30) -> DivergentValue:
    """A value of a divergent pFq (p > q + 1) under an explicit summation prescription (never a canonical value).

    ``summation="mb"``: the Mellin–Barnes integral (DLMF 16.5.1) with principal (-z)^s, analytic in |ph(-z)| < pi
    (continued to (p - q + 1) pi/2); equal to the convergent left residue series for p >= q + 2. 2F0 through Arb's
    U (certified): 2F0(a, b; ; z) = (-1/z)^a U(a, 1 + a - b, -1/z); other p = q + 2 (3F1, ...) with distinct a_i mod
    1: sum_i C_i (-z)^(-a_i) (q+1)F(p-1)(a_i, 1 + a_i - b; 1 + a_i - a_(j != i); (-1)^(p+q+1)/z) by Arb (certified); with
    integer differences of the a_i: the exact residues (logarithms) summed numerically (crosschecked). On the
    Stokes line z > 0 give ``direction`` = "above"/"below" (the lateral sums z +- i0).
    ``summation="borel"``: Borel–Laplace along the ray ph u = ``direction`` (radians, default 0): int e^(-u)
    pF(q+1)(a; b, 1; z u) du, p = q + 2 (mpmath; heuristic, a cross-check of the MB value off the Stokes line).
    """
    spec = hyper_spec(F, z=z)
    if spec.kind != "pfq" or spec.p <= spec.q + 1:
        raise UnsupportedDomainError("hyper_divergent is for p > q + 1 (other pFq have a canonical value: hyper_eval)")
    zz = _as_expr(spec.z if z is None else z)
    if summation is None:
        raise NoCertifiedMethod(f"{spec.name()} is a divergent series (p > q + 1): no value without a summation "
                                "prescription", hint="hyper_divergent(F, summation='mb') or summation='borel'")
    zq = qqi(zz)
    if zq is None:
        raise UnsupportedDomainError("hyper_divergent needs a numeric (Gaussian rational) z")
    on_stokes = zq.im == 0 and zq.re > 0
    if summation == "mb":
        if spec.p != spec.q + 2:
            raise NoCertifiedMethod("the MB value is implemented for p = q + 2 (2F0, 3F1, ...)")
        if on_stokes:
            if direction not in ("above", "below"):
                raise BranchRequired("z > 0 lies on the Stokes line / cut of the MB value: give direction='above' or "
                                     "'below' (the lateral sums at z + i0, z - i0)")
        sign = 0 if not on_stokes else (1 if direction == "above" else -1)
        reg = spec.regularized
        if spec.p == 2 and spec.q == 0:
            a, b = spec.a
            x = -1 / zz
            if sign == 0:
                e = (-1 / zz) ** a * api.hypergeometricU(a, 1 + a - b, x)
                v = api.evaluate(e, backend="arb", digits=digits)
            else:
                v = _u_lateral(a, b, zq, sign, digits)
            return DivergentValue(_cb(v), "mb", "|ph(-z)| < pi (continued to 3 pi/2)", "numerically_enclosed",
                                  "2F0(a, b; ; z) = (-1/z)^a U(a, 1 + a - b, -1/z) (DLMF 13.7.3 / 16.5.1), Arb's U")
        if sign != 0:
            raise NoCertifiedMethod("lateral MB sums on the Stokes line are implemented for 2F0")
        a = list(spec.a)
        distinct = all(_int_value(_simp(a[i] - a[j])) is None for i in range(len(a)) for j in range(i + 1, len(a)))
        if distinct:
            w = number((-1) ** (spec.p + spec.q + 1)) / zz
            terms = []
            for i, ai in enumerate(a):
                C = number(1)
                for x in spec.b:
                    C = C * (number(1) if reg else api.gamma(x)) / api.gamma(x - ai)
                for j, aj in enumerate(a):
                    if j != i:
                        C = C * api.gamma(aj - ai) / api.gamma(aj)
                up = [ai] + [1 + ai - x for x in spec.b]
                lo = [1 + ai - aj for j, aj in enumerate(a) if j != i]
                terms.append(C * (-zz) ** (-ai) * api.hypergeometricPFQ(up, lo, w))
            v = api.evaluate(api.add(*terms), backend="arb", digits=digits)
            return DivergentValue(_cb(v), "mb", "|ph(-z)| < pi", "numerically_enclosed" if v.certified else "heuristic",
                                  "MB integral closed to the left: sum_i C_i (-z)^(-a_i) (q+1)F(p-1)(...; "
                                  "(-1)^(p+q+1)/z), entire series summed by Arb")
        rep = hyper_mb_representation(spec, z=zz)
        v, used = _sum_residues(rep, "left", digits)
        return DivergentValue(v, "mb", "|ph(-z)| < pi", "numerically_crosschecked",
                              f"MB integral closed to the left: {used} exact residues (colliding poles: logarithms)")
    if summation == "borel":
        if spec.p != spec.q + 2:
            raise NoCertifiedMethod("Borel–Laplace summation is implemented for p = q + 2")
        th = 0.0 if direction is None else float(direction)
        import mpmath
        zc = complex(zq)
        if abs(((th + math.atan2(zc.imag, zc.real)) + math.pi) % (2 * math.pi) - math.pi) < 1e-12:
            raise BranchRequired("the Borel–Laplace ray meets the singularity of the Borel transform at u = 1/z: "
                                 "choose another direction")
        with mpmath.workdps(digits + 15):
            a = [_mpq(y, digits + 15) for y in spec.a]
            b = [_mpq(y, digits + 15) for y in spec.b] + [1]
            zm = _mpq(zz, digits + 15)
            ray = mpmath.expj(th)

            def f(r):
                u = r * ray
                return mpmath.exp(-u) * mpmath.hyper(a, b, zm * u) * ray
            val = mpmath.quad(f, [0, 1, 4, 16, mpmath.inf])
            if spec.regularized:
                for x in b[:-1]:
                    val /= mpmath.gamma(x)
        v = api.evaluate(_mp_to_expr(val, digits), backend="arb", digits=digits)
        return DivergentValue(_cb(v), "borel", f"the half-plane around ph u = {th:g} away from the Stokes line ph z = -{th:g}",
                              "heuristic", "Borel–Laplace: int_0^oo e^(-u) pF(q+1)(a; b, 1; z u) du along the ray "
                              f"ph u = {th:g} (mpmath quadrature; the Borel transform continued by mpmath)")
    raise UnsupportedDomainError("summation must be 'mb' or 'borel'")


def _mp_to_expr(v, digits):
    """An mpmath number as an exact Expr (its binary value)."""
    import mpmath
    with mpmath.workdps(max(mpmath.mp.dps, digits + 20)):
        re = _mpf_fraction(mpmath.re(v))
        im = _mpf_fraction(mpmath.im(v))
    return api.rational(re.numerator, re.denominator) + I * api.rational(im.numerator, im.denominator)


def _mpf_fraction(x) -> Fraction:
    import mpmath
    sign, man, exp, _ = (x if isinstance(x, mpmath.mpf) else mpmath.mpf(x))._mpf_
    v = Fraction(int(man)) * (Fraction(2) ** int(exp))
    return -v if sign else v


def _u_lateral(a, b, zq, sign: int, digits: int):
    """(-1/z)^a U(a, 1 + a - b, -1/z) at z + sign*i0 for z > 0 (x = -1/z on the cut of U). z + i0 <-> x + i0: the
    principal values of U and of the power (continuous from above, Arb); z - i0: the complex conjugate of the value
    with conjugated parameters (Schwarz reflection; exact for any parameters)."""
    zz = zq.expr()
    if sign > 0:
        e = (-1 / zz) ** a * api.hypergeometricU(a, 1 + a - b, -1 / zz)
        return api.evaluate(e, backend="arb", digits=digits)
    ca, cb = api.conjugate(_as_expr(a)), api.conjugate(_as_expr(b))
    e = api.conjugate((-1 / zz) ** ca * api.hypergeometricU(ca, 1 + ca - cb, -1 / zz))
    return api.evaluate(e, backend="arb", digits=digits)


def _mpq(e, dps):
    """An exact Gaussian rational as an mpmath number (mpf when real)."""
    import mpmath
    q = qqi(_as_expr(e))
    with mpmath.workdps(dps):
        re = mpmath.mpf(q.re.numerator) / q.re.denominator
        if q.im == 0:
            return re
        return mpmath.mpc(re, mpmath.mpf(q.im.numerator) / q.im.denominator)
