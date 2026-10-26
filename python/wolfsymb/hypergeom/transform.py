"""The 2F1 transformation graph with branch actions (HG-08; HGE-1 §8.1, DLMF 15.8).

Nodes are the six arguments of Kummer's solutions, z, 1 - z, 1/z, 1/(1 - z), z/(z - 1), 1 - 1/z; each edge is a
connection formula F(a, b; c; z) = sum_k coefficient_k * (branch factors)_k * F(a_k, b_k; c_k; w) with Gamma
coefficients, a region where it holds with principal branches of its powers, a resonance condition (the formula
breaks down when an exponent difference is an integer: then the combined limit is taken by
``hypergeom.poles.hyper_parameter_limit``) and branch actions: the phase each term acquires under a loop around
the point where its argument w vanishes (where all its series are single valued).

Every formula is the principal value of F on C minus [1, oo); on the cut z > 1 the principal powers give the
limit from below, which is Mathematica's convention (docs/hypergeom-contract.md §1).

``choose_2f1_representation`` ranks the applicable edges by an estimated cost: the number of series terms for the
requested digits (from |w|) inflated by the digits lost to cancellation between the terms (conditioning, from a
low-precision estimate); when no transformed series converges (near exp(+-i pi/3)) it selects ODE transport.
``hyper_2f1_transform_eval`` evaluates the chosen representation with certified Arb series (each |w| < 1).
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field

from .. import _core, api
from ..api import Expr, I, number, pi
from ..errors import NoCertifiedMethod, ResonanceNeedsLimit, UnsupportedDomainError
from .continuation import CBall, _as_expr, _int_value, _need_qqi, _simp, hyper_spec, qqi

__all__ = ["Transformation", "TransformTerm", "BranchFactor", "Representation", "TRANSFORMATIONS",
           "hyper_transform", "hyper_transformations", "choose_2f1_representation", "hyper_2f1_transform_eval"]

G = api.gamma


@dataclass(frozen=True)
class BranchFactor:
    """base(z)^exponent with the principal branch; ``points``: where the base vanishes or is infinite (the
    points around which the factor is multivalued)."""

    base: object          # callable z -> Expr
    exponent: Expr
    points: tuple
    text: str

    def expr(self, z):
        return self.base(_as_expr(z)) ** self.exponent

    def phase(self, point) -> Expr:
        """Multiplier after one positive loop around ``point`` (counterclockwise for finite points, clockwise in z
        i.e. positive in 1/z for infinity)."""
        if point not in self.points:
            return number(1)
        sign = -1 if point == "infinity" else 1     # a positive loop around infinity is clockwise in z
        return api.exp(2 * pi * I * sign * self.exponent)


@dataclass
class TransformTerm:
    coefficient: Expr
    factors: tuple
    params: tuple          # (a', b', c')
    w: object              # callable z -> Expr

    def expr(self, z, head=None) -> Expr:
        z = _as_expr(z)
        f = head or api.hypergeometric2F1
        e = self.coefficient
        for bf in self.factors:
            e = e * bf.expr(z)
        return e * f(*self.params, self.w(z))

    def describe(self) -> str:
        fs = " ".join(bf.text for bf in self.factors)
        return f"{self.coefficient} {fs} 2F1({self.params[0]}, {self.params[1]}; {self.params[2]}; w)".replace("  ", " ")


@dataclass
class Transformation:
    """An edge of the 2F1 transformation graph (target argument ``w``)."""

    name: str
    w_text: str
    w: object                        # callable z -> Expr (also used numerically)
    build: object                    # callable (a, b, c) -> list[TransformTerm]
    region: str                      # where the formula holds with principal branches
    resonance: object = None         # callable (a, b, c) -> Expr that must not be an integer
    resonance_text: str = ""
    vanishes_at: object = None       # the point where w = 0 (branch actions are local there)
    dlmf: str = ""

    def resonant(self, a, b, c) -> bool:
        if self.resonance is None:
            return False
        return _int_value(self.resonance(a, b, c)) is not None

    def terms(self, a, b, c) -> list:
        return self.build(_as_expr(a), _as_expr(b), _as_expr(c))

    def branch_action(self, a, b, c) -> list:
        """Phases of the terms under one positive loop around the point where w vanishes (the local monodromy of
        F in this representation: diagonal in its terms)."""
        out = []
        for t in self.terms(a, b, c):
            ph = number(1)
            for bf in t.factors:
                ph = ph * bf.phase(self.vanishes_at)
            out.append(_simp(ph))
        return out

    def __repr__(self):
        return f"Transformation({self.name}: z -> {self.w_text}; {self.region}; {self.dlmf})"


def _one(a, b, c):
    return [TransformTerm(number(1), (), (a, b, c), lambda z: z)]


def _euler(a, b, c):
    return [TransformTerm(number(1), (BranchFactor(lambda z: 1 - z, _simp(c - a - b), (1, "infinity"),
                                                   "(1-z)^(c-a-b)"),), (_simp(c - a), _simp(c - b), c),
                          lambda z: z)]


def _pfaff(a, b, c):
    return [TransformTerm(number(1), (BranchFactor(lambda z: 1 - z, _simp(-a), (1, "infinity"), "(1-z)^(-a)"),),
                          (a, _simp(c - b), c), lambda z: z / (z - 1))]


def _one_minus(a, b, c):
    A1 = G(c) * G(c - a - b) / (G(c - a) * G(c - b))
    A2 = G(c) * G(a + b - c) / (G(a) * G(b))
    return [TransformTerm(A1, (), (a, b, _simp(a + b - c + 1)), lambda z: 1 - z),
            TransformTerm(A2, (BranchFactor(lambda z: 1 - z, _simp(c - a - b), (1, "infinity"), "(1-z)^(c-a-b)"),),
                          (_simp(c - a), _simp(c - b), _simp(c - a - b + 1)), lambda z: 1 - z)]


def _inverse(a, b, c):
    B1 = G(c) * G(b - a) / (G(b) * G(c - a))
    B2 = G(c) * G(a - b) / (G(a) * G(c - b))
    return [TransformTerm(B1, (BranchFactor(lambda z: -z, _simp(-a), (0, "infinity"), "(-z)^(-a)"),),
                          (a, _simp(a - c + 1), _simp(a - b + 1)), lambda z: 1 / z),
            TransformTerm(B2, (BranchFactor(lambda z: -z, _simp(-b), (0, "infinity"), "(-z)^(-b)"),),
                          (b, _simp(b - c + 1), _simp(b - a + 1)), lambda z: 1 / z)]


def _inverse_one_minus(a, b, c):
    C1 = G(c) * G(b - a) / (G(b) * G(c - a))
    C2 = G(c) * G(a - b) / (G(a) * G(c - b))
    return [TransformTerm(C1, (BranchFactor(lambda z: 1 - z, _simp(-a), (1, "infinity"), "(1-z)^(-a)"),),
                          (a, _simp(c - b), _simp(a - b + 1)), lambda z: 1 / (1 - z)),
            TransformTerm(C2, (BranchFactor(lambda z: 1 - z, _simp(-b), (1, "infinity"), "(1-z)^(-b)"),),
                          (b, _simp(c - a), _simp(b - a + 1)), lambda z: 1 / (1 - z))]


def _one_minus_inverse(a, b, c):
    A1 = G(c) * G(c - a - b) / (G(c - a) * G(c - b))
    A2 = G(c) * G(a + b - c) / (G(a) * G(b))
    return [TransformTerm(A1, (BranchFactor(lambda z: z, _simp(-a), (0, "infinity"), "z^(-a)"),),
                          (a, _simp(a - c + 1), _simp(a + b - c + 1)), lambda z: 1 - 1 / z),
            TransformTerm(A2, (BranchFactor(lambda z: 1 - z, _simp(c - a - b), (1, "infinity"), "(1-z)^(c-a-b)"),
                               BranchFactor(lambda z: z, _simp(a - c), (0, "infinity"), "z^(a-c)")),
                          (_simp(c - a), _simp(1 - a), _simp(c - a - b + 1)), lambda z: 1 - 1 / z)]


TRANSFORMATIONS = {
    "identity": Transformation("identity", "z", lambda z: z, _one, "|z| < 1 (the defining series)",
                               vanishes_at=0, dlmf="15.2.1"),
    "euler": Transformation("euler", "z", lambda z: z, _euler, "z not in [1, oo); series for |z| < 1",
                            vanishes_at=0, dlmf="15.8.1"),
    "pfaff": Transformation("pfaff", "z/(z-1)", lambda z: z / (z - 1), _pfaff,
                            "z not in [1, oo); series for Re z < 1/2", vanishes_at=0, dlmf="15.8.1"),
    "1-z": Transformation("1-z", "1-z", lambda z: 1 - z, _one_minus,
                          "|arg(1-z)| < pi, |arg z| < pi; series for |1-z| < 1",
                          resonance=lambda a, b, c: c - a - b, resonance_text="c - a - b in Z",
                          vanishes_at=1, dlmf="15.8.4 / 15.10.21"),
    "1/z": Transformation("1/z", "1/z", lambda z: 1 / z, _inverse, "|arg(-z)| < pi; series for |z| > 1",
                          resonance=lambda a, b, c: a - b, resonance_text="a - b in Z",
                          vanishes_at="infinity", dlmf="15.8.2"),
    "1/(1-z)": Transformation("1/(1-z)", "1/(1-z)", lambda z: 1 / (1 - z), _inverse_one_minus,
                              "|arg(-z)| < pi; series for |1-z| > 1",
                              resonance=lambda a, b, c: a - b, resonance_text="a - b in Z",
                              vanishes_at="infinity", dlmf="15.8.3"),
    "1-1/z": Transformation("1-1/z", "1-1/z", lambda z: 1 - 1 / z, _one_minus_inverse,
                            "|arg z| < pi, |arg(1-z)| < pi; series for Re z > 1/2",
                            resonance=lambda a, b, c: c - a - b, resonance_text="c - a - b in Z",
                            vanishes_at=1, dlmf="15.8.5 / 15.10.25"),
}


def _abc(F):
    spec = hyper_spec(F)
    if not (spec.kind == "pfq" and spec.p == 2 and spec.q == 1):
        raise UnsupportedDomainError("the transformation graph is for 2F1")
    if spec.regularized:
        raise UnsupportedDomainError("apply the transformations to the ordinary 2F1 (regularized: divide by Gamma(c))")
    return spec.a[0], spec.a[1], spec.b[0], spec.z


def hyper_transformations(F) -> list:
    """The edges of the 2F1 transformation graph that apply to F (non-resonant for its parameters)."""
    a, b, c, _ = _abc(F)
    return [t for t in TRANSFORMATIONS.values() if not t.resonant(a, b, c)]


def hyper_transform(F, to: str = "1-z"):
    """F = 2F1(a, b; c; z) rewritten by the edge ``to`` ("euler", "pfaff", "1-z", "1/z", "1/(1-z)", "1-1/z") as a
    sum of 2F1 heads with Gamma coefficients and principal branch factors. Resonant parameters (the exponent
    difference an integer) go through hypergeom.poles.hyper_parameter_limit (the combined limit, with logarithms);
    without it, ResonanceNeedsLimit is raised."""
    a, b, c, z = _abc(F)
    if to not in TRANSFORMATIONS:
        raise UnsupportedDomainError(f"unknown transformation {to!r}; known: {', '.join(TRANSFORMATIONS)}")
    T = TRANSFORMATIONS[to]
    if T.resonant(a, b, c):
        m = _int_value(T.resonance(a, b, c))
        try:
            from .poles import hyper_parameter_limit
        except ImportError as exc:   # pragma: no cover - the poles module is part of the package
            raise ResonanceNeedsLimit(f"{T.resonance_text}: the {to} formula needs a combined limit") from exc
        constraint = (c - a - b) if to in ("1-z", "1-1/z") else (a - b)
        if to not in ("1-z", "1-1/z") and m < 0:      # the limit is stated for a nonnegative gap b - a = m
            constraint, m = b - a, -m
        try:
            return hyper_parameter_limit(api.hypergeometric2F1(a, b, c, z), constraint=constraint, value=m)
        except Exception as exc:  # noqa: BLE001
            raise ResonanceNeedsLimit(f"{T.resonance_text} (= {m}): the {to} formula needs a combined limit; "
                                      f"hyper_parameter_limit failed: {exc}") from exc
    return api.add(*[t.expr(z) for t in T.terms(a, b, c)])


@dataclass
class Representation:
    """The chosen evaluation route for 2F1 at a point, with the ranking that led to it."""

    method: str                       # a TRANSFORMATIONS key, or "transport"
    w: complex | None
    cost: float
    candidates: list = field(default_factory=list)   # (name, |w|, terms, digits lost, cost, note)

    def explain(self) -> str:
        lines = [f"chosen: {self.method}" + (f" (|w| = {abs(self.w):.3g})" if self.w is not None else "")]
        for name, aw, n, lost, cost, note in self.candidates:
            lines.append(f"  {name:8s} |w|={aw:.3g} terms~{n} lost~{lost:.1f} digits cost~{cost:.0f} {note}")
        return "\n".join(lines)


def _num(e, dps=30):
    import mpmath
    q = qqi(e)
    if q is not None:
        return mpmath.mpc(float(q.re), float(q.im))
    return mpmath.mpc(complex(api.evaluate(e, backend="arb", digits=dps)))


def choose_2f1_representation(a, b, c, z, digits: int = 30) -> Representation:
    """Rank the transformation-graph routes for 2F1(a, b; c; z) by cost (series terms for ``digits``) times the
    digits lost to cancellation; resonant edges are skipped; ODE transport when no series converges fast."""
    import mpmath
    a, b, c = _as_expr(a), _as_expr(b), _as_expr(c)
    zq = _need_qqi(z)
    zc = complex(zq)
    cands = []
    best = None
    with mpmath.workdps(20):
        av, bv, cv = _num(a), _num(b), _num(c)
        for name, T in TRANSFORMATIONS.items():
            try:
                wv = complex(T.w(zc)) if not (name in ("1/z",) and zc == 0) else math.inf
            except ZeroDivisionError:
                continue
            aw = abs(wv)
            if aw >= 0.95:
                cands.append((name, aw, 0, 0.0, math.inf, "no fast convergence"))
                continue
            if T.resonant(a, b, c):
                cands.append((name, aw, 0, 0.0, math.inf, "resonant: " + T.resonance_text))
                continue
            terms = T.terms(a, b, c)
            n = int(math.ceil(digits / max(1e-9, -math.log10(aw)))) if aw > 0 else 1
            # conditioning: sum |term| / |sum| at low precision
            lost = 0.0
            try:
                tv = []
                for t in terms:
                    pa, pb, pc = (_num(x) for x in t.params)
                    e = complex(api.evaluate(t.coefficient, backend="arb", digits=15))
                    for bf in t.factors:
                        e *= complex(mpmath.power(_num(bf.base(zq.expr())), _num(bf.exponent)))
                    e *= complex(mpmath.hyp2f1(pa, pb, pc, wv))
                    tv.append(e)
                tot = abs(sum(tv))
                big = sum(abs(x) for x in tv)
                if tot > 0 and big > 0:
                    lost = max(0.0, math.log10(big / tot))
            except Exception:  # noqa: BLE001
                lost = 0.0
            cost = len(terms) * n * (1 + lost / max(digits, 1))
            cands.append((name, aw, n, lost, cost, ""))
            if best is None or cost < best[1]:
                best = (name, cost, wv)
    if best is None:
        return Representation("transport", None, math.inf, cands)
    return Representation(best[0], best[2], best[1], cands)


def hyper_2f1_transform_eval(a, b, c, z, digits: int = 30, method: str = "auto"):
    """2F1(a, b; c; z) (principal value) by the transformation graph: (CBall, Representation). Each transformed
    series is summed by Arb with a certified tail (|w| < 1); ``method="transport"`` (chosen automatically when no
    series converges) continues the ODE from 0 instead (hypergeom.germ)."""
    rep = choose_2f1_representation(a, b, c, z, digits) if method == "auto" else Representation(method, None, 0.0)
    zq = _need_qqi(z)
    if rep.method == "transport":
        from .germ import hyper_germ
        g = hyper_germ(([a, b], [c]), at=zq, digits=digits)
        return g.value, rep
    T = TRANSFORMATIONS[rep.method]
    if T.resonant(_as_expr(a), _as_expr(b), _as_expr(c)):
        raise ResonanceNeedsLimit(f"{T.resonance_text}: use another route (hyper_continue) or the combined limit")
    rows = []
    ze = zq.expr()
    for t in T.terms(a, b, c):
        co = t.coefficient
        for bf in t.factors:
            co = co * bf.expr(ze)
        rows.append([co, t.params[0], t.params[1], t.params[2], t.w(ze)])
    res = _core.holo_eval_2f1_terms(rows, digits)
    return CBall.from_dump(res[0]), rep
