"""The representation planner behind hyper_eval (HG-07; HGE-1 §10, §5.3-5.4, §4.4, §12.5).

A hypergeometric value has many legal representations. The planner builds them as an explicit graph from the target
(one head with exact numerical parameters and argument) and picks the cheapest route that delivers the requested
evidence:

=====================  =================================================================================================
edge (method)          identity / operation, and how the number is certified
=====================  =================================================================================================
``arb_direct``         the head's own Arb evaluation (acb_hypgeom_0f1/1f1/u/2f1/pfq with the exact-integer-difference
                       flags, exact terminating sums, Gauss's sum): a certified ball. Plan decision 2: Arb first.
``special_case``       a closed form from hyper_simplify (preconditions decided exactly), evaluated by Arb.
``transformation``     an edge of the 2F1 transformation graph (DLMF 15.8: Euler, Pfaff, 1-z, 1/z, 1/(1-z), 1-1/z) with
                       its principal branch factors; every transformed series summed by Arb with a certified tail.
``parameter_shifts``   an anchor in a good parameter region (the Euler-integral strip Re(c) > Re(b) > 0, or a convergent
                       anchor), then F(target) = sum_k r_k theta^k F(anchor) with EXACT rational r_k from the contiguity
                       relations (shifts.hyper_shift_reduce, lattice path avoiding the singular divisors); long shifts
                       in one direction use the three-term recurrence with a Poincare-Perron stability analysis
                       (forward / Olver / Miller, shifts.propagate_recurrence).
``transport``          the ODE germ: certified Taylor/Frobenius transport from the root along the principal path (or
                       the given path, which fixes the sheet), cpp/holonomic.
``asymptotic``         Kummer U at large |z| (DLMF 13.7.3 with Olver's bound 13.7.5) or the convergent expansion of
                       q+1Fq at infinity (canonical Frobenius basis, connection constants by certified transport).
``resonant_limit``     2F1 near z = 1 with c - a - b in Z (near infinity with a - b in Z): the combined limit of the
                       connection formula (poles.hyper_parameter_limit) - numerically the canonical log-Frobenius
                       expansion at the point, whose constants are certified by transport.
``connection_value``   q+1Fq exactly at z = 1 with Re(sum b - sum a) > 0: the coefficient of the exponent-0 Frobenius
                       element at 1 in the certified connection matrix 0 -> 1 (the other elements vanish there).
``mpmath``             mpmath's value without an error bound (trust ``heuristic``); only with certified=False.
=====================  =================================================================================================

Each candidate carries its identity and assumptions, branch action, a predicted cost (microseconds, a deterministic
model calibrated on this machine) and conditioning (digits lost), and the trust it can deliver. The score is
cost x trust penalty x (1 + digits lost / digits) x goal factor; candidates whose cheap lower bound already exceeds
the best score are not refined (branch and bound; their lower bound is shown). ``goal``: ``certified`` (default:
only enclosures), ``fast_float`` (cheapest at <= 17 digits), ``continuation`` (the ODE germ, with its sheet),
``symbolic_relation`` (routes that yield an exact relation: special case, transformation, shift reduction,
resonant limit). ``method=`` forces one edge, ``allow=[...]`` restricts the set. ``Plan.explain()`` lists the chosen
nodes and why every alternative was rejected. Plans are deterministic functions of the input and the options
(``cache=True`` reuses the method of an earlier plan with the same signature: region, flags, options), and
``Plan.replay()`` re-executes exactly the recorded route.

Certified propagation of parameter recurrences (HGE §5.4, said explicitly): the anchors are Arb balls; the exact
reduction multiplies them by exact rational coefficients, and the three-term recurrence is run as an interval
transfer-matrix product (exact coefficient matrices times complex balls, outward dyadic rounding) at a working
precision raised by the predicted loss. The Olver/Miller value (mpmath, shifts.propagate_recurrence) gives the
direction and the non-certified number; in certified mode it must lie inside the interval enclosure (a-posteriori
check), and the enclosure is what is returned.
"""

from __future__ import annotations

import cmath
import math
from collections import OrderedDict
from dataclasses import dataclass, field
from fractions import Fraction

from .. import api
from ..api import Expr, number
from ..errors import (NoCertifiedMethod, NoStableRecurrence, NumericalPrecisionError, ParameterPole,
                      SingularShiftOperator, UnsupportedDomainError, InsufficientBoundaryData)
from .continuation import CBall, ContinuationPath, HyperSpec, QQi, hyper_spec, qqi

__all__ = ["Plan", "PlanNode", "Candidate", "hyper_plan", "recurrent_hypergeom_case", "RecurrenceCase",
           "METHODS", "GOALS", "clear_plan_cache", "plan_cache_info", "ball_to_cball", "cball_to_ball",
           "parameter_ladder", "DIRECTIONS"]

GOALS = ("certified", "fast_float", "continuation", "symbolic_relation")
METHODS = ("arb_direct", "special_case", "transformation", "connection_value", "unit_argument", "resonant_limit",
           "asymptotic", "transport", "parameter_shifts", "divergent_summation", "parameter_derivative",
           "appell_series", "pfaffian_transport", "mpmath")
# the edges of a univariate head (parameter derivatives and Appell heads have their own graphs)
_UNIVARIATE = ("arb_direct", "special_case", "transformation", "connection_value", "unit_argument", "resonant_limit",
               "asymptotic", "transport", "parameter_shifts", "divergent_summation", "mpmath")
_ALIASES = {"flint": "arb_direct", "arb": "arb_direct", "direct": "arb_direct", "heads": "arb_direct",
            "special": "special_case", "closed_form": "special_case", "transform": "transformation",
            "transformations": "transformation", "contiguous": "parameter_shifts", "shifts": "parameter_shifts",
            "recurrence": "parameter_shifts", "ode": "transport", "germ": "transport", "taylor": "transport",
            "continuation": "transport", "asymptotics": "asymptotic", "limit": "resonant_limit",
            "resonant": "resonant_limit", "connection": "connection_value", "heuristic": "mpmath",
            "near_one": "unit_argument", "pfq_near_one": "unit_argument", "buhring": "unit_argument",
            "divergent": "divergent_summation", "summation": "divergent_summation", "borel": "divergent_summation",
            "mb": "divergent_summation", "derivative": "parameter_derivative", "series": "appell_series",
            "double_series": "appell_series", "pfaffian": "pfaffian_transport", "multi": "pfaffian_transport"}
ENCLOSED = ("symbolically_certified", "numerically_enclosed")
_TRUST_PENALTY = {"symbolically_certified": 1.0, "numerically_enclosed": 1.0, "numerically_crosschecked": 3.0,
                  "heuristic": 20.0}
_SHEET_MSG = "a path selects a sheet: only the ODE germ (transport) follows it"
_RELATION_METHODS = ("special_case", "transformation", "parameter_shifts", "resonant_limit")
DIRECTIONS = ("forward", "backward_miller", "olver", "boundary_value", "fallback")   # Plan.direction values


def _canon(m):
    if m is None:
        return None
    m = str(m).lower()
    m = _ALIASES.get(m, m)
    if m not in METHODS and m != "auto":
        raise ValueError(f"unknown method {m!r}; methods: {', '.join(METHODS)} (aliases: {', '.join(_ALIASES)})")
    return m


# ============================================================================================== balls


def _dec_frac(s: str) -> tuple:
    """(Fraction value, Fraction ulp of the last printed digit) of a decimal string like '-1.25e-3'."""
    s = s.strip()
    if s in ("", "0", "-0", "+0"):
        return Fraction(0), Fraction(0)
    mant, _, exp = s.lower().partition("e")
    e = int(exp) if exp else 0
    frac_digits = len(mant.split(".")[1]) if "." in mant else 0
    return Fraction(s), Fraction(10) ** (e - frac_digits)


def ball_to_cball(b) -> CBall:
    """An exact CBall containing an api.Ball: the decimal midpoints are rounded to the printed digits, so one unit
    in the last printed place is added to Arb's radius."""
    re, ure = _dec_frac(b.real)
    im, uim = _dec_frac(b.imag)
    rad = getattr(b, "radius_exact", None)        # the exact radius (any magnitude) when the Ball carries it
    if rad is None:
        rad = Fraction(b.radius) if math.isfinite(b.radius) else Fraction(10) ** 300
        if math.isinf(b.radius):
            rad = max(rad, Fraction(10) ** 300 * (abs(re) + abs(im)))
    return CBall(re, im, rad + ure, rad + uim)


def _ball(e: Expr, digits: int) -> CBall:
    """Arb value of an exact expression as a CBall: heads through Arb's jets (exact dyadic midpoints, separate
    real/imaginary radii), sums and products of them in ball arithmetic, anything else through evaluate()."""
    q = qqi(e)
    if q is not None:
        return CBall(q.re, q.im)
    digits = max(5, int(digits))
    if e.kind == "call":
        from .special import describe
        d = describe(e)
        if d is not None and _generic_head(d):
            zq = qqi(d[2])
            if zq is not None and zq != QQi(1):
                from .continuation import arb_jet
                try:
                    return arb_jet(e, zq, 1, digits)[0]
                except (NoCertifiedMethod, ParameterPole):
                    raise
                except Exception:  # noqa: BLE001 - fall back to the expression evaluator
                    pass
    elif e.kind in ("add", "mul"):
        parts = [_ball(x, digits + 2) for x in e.args]
        out = parts[0]
        for x in parts[1:]:
            out = out + x if e.kind == "add" else out * x
        return out
    return ball_to_cball(api.evaluate(e, backend="arb", digits=digits))


def cball_to_ball(c: CBall, digits: int):
    """An api.Ball that still encloses the CBall: midpoints printed with enough digits that their rounding is
    small, and the rounding added to the radius."""
    import mpmath as mp
    acc = _acc(c)
    D = int(max(digits, min(acc, 4 * digits) if math.isfinite(acc) else digits)) + 8
    with mp.workdps(D + 10):
        re = mp.mpf(c.re.numerator) / c.re.denominator
        im = mp.mpf(c.im.numerator) / c.im.denominator
        rs, ims = mp.nstr(re, D, min_fixed=-5, max_fixed=5), mp.nstr(im, D, min_fixed=-5, max_fixed=5)
    err = max(abs(c.re - Fraction(rs)), abs(c.im - Fraction(ims)))
    exact_rad = max(c.re_rad, c.im_rad) + err
    rad = CBall(0, 0, exact_rad).radius * (1 + 1e-15) if exact_rad else 0.0
    from .continuation import rad_text
    return api.Ball(rs, ims if c.im != 0 or c.im_rad else "0", rad, _fsafe(c.re), _fsafe(c.im), True,
                    rad_text(exact_rad))


def _generic_head(d) -> bool:
    """No integer parameter <= 0 and not regularized: Arb's jet equals the head's value (the special conventions
    - terminating sums before a lower pole, shifted regularized series - are the head evaluator's)."""
    upper, lower, z, reg, tricomi = d
    if reg:
        return False
    for x in list(upper) + list(lower):
        q = qqi(x)
        if q is not None and q.im == 0 and q.re.denominator == 1 and q.re <= 0:
            return False
    return True


def _exact(x) -> CBall:
    q = qqi(x)
    if q is None:
        raise TypeError(f"not an exact Gaussian rational: {x!r}")
    return CBall(q.re, q.im)


def _round_frac(x: Fraction, bits: int) -> tuple:
    """(dyadic value, error bound) with ``bits`` significant bits."""
    if x == 0 or x.denominator & (x.denominator - 1) == 0 and x.numerator.bit_length() <= bits:
        return x, Fraction(0)
    e = x.numerator.bit_length() - x.denominator.bit_length()
    k = bits - e
    if k >= 0:
        m = (x.numerator << k) // x.denominator
        v = Fraction(m, 1 << k)
        err = Fraction(1, 1 << k)
    else:
        m = x.numerator // (x.denominator << -k)
        v = Fraction(m << -k)
        err = Fraction(1 << -k)
    return v, err


def _up(x: Fraction) -> Fraction:
    """A short dyadic number >= x >= 0."""
    if x == 0:
        return Fraction(0)
    v, err = _round_frac(x, 30)          # v <= x < v + err
    return v + err


def _round(c: CBall, bits: int) -> CBall:
    """Round the midpoints to ``bits`` significant bits, adding the rounding errors to the radii (outward)."""
    re, e1 = _round_frac(c.re, bits)
    im, e2 = _round_frac(c.im, bits)
    return CBall(re, im, _up(c.re_rad + e1), _up(c.im_rad + e2))


def _fsafe(x) -> float:
    """float(x) without OverflowError (values beyond 1e308 become +-inf; only display fields use it)."""
    try:
        return float(x)
    except OverflowError:
        return math.inf if x > 0 else -math.inf


def _log10(x: Fraction) -> float:
    return math.log10(x.numerator) - math.log10(x.denominator)


def _acc(c: CBall) -> float:
    """Relative accuracy in digits (inf when exact); also for values beyond the double range."""
    try:
        return c.accuracy_digits()
    except OverflowError:
        rad = max(c.re_rad, c.im_rad)
        mag = max(abs(c.re), abs(c.im))
        if rad == 0:
            return math.inf
        if mag == 0:
            return -math.inf
        return _log10(Fraction(mag)) - _log10(Fraction(rad))


# ============================================================================================== data


@dataclass
class PlanNode:
    """One node of a route: what is computed (``text``), the identity or continuation operation it uses, its
    assumptions, the branch action, and its predicted cost (microseconds) and conditioning (digits lost)."""

    kind: str
    text: str
    identity: str = ""
    assumptions: tuple = ()
    branch: str = ""
    cost: float = 0.0
    condition: float = 0.0

    def describe(self) -> str:
        out = f"[{self.kind}] {self.text}"
        if self.identity:
            out += f"\n      identity: {self.identity}"
        if self.assumptions:
            out += "\n      assumptions: " + "; ".join(self.assumptions)
        if self.branch:
            out += f"\n      branch: {self.branch}"
        return out


@dataclass
class Candidate:
    """A route through the representation graph for one method: status ``chosen``, ``applicable`` (costlier),
    ``pruned`` (its lower bound already exceeded the best score), ``rejected`` (applicable but excluded: trust,
    goal, method, allow), ``not_applicable``."""

    method: str
    status: str = "applicable"
    reason: str = ""
    cost: float = math.inf
    condition: float = 0.0
    trust: str = "numerically_enclosed"
    nodes: list = field(default_factory=list)
    params: dict = field(default_factory=dict)
    score: float = math.inf
    lower_bound: bool = False

    @property
    def ok(self) -> bool:
        return self.status in ("applicable", "chosen")


def _fmt_cost(us: float) -> str:
    if not math.isfinite(us):
        return "inf"
    if us < 1000:
        return f"{us:.0f} us"
    if us < 1e6:
        return f"{us / 1000:.1f} ms"
    return f"{us / 1e6:.1f} s"


class Plan:
    """An evaluation plan (HGE §4.1 EvaluationPlan): the chosen route (``nodes``, ``edges``), the alternatives
    with the reasons they were not taken, ``estimated_cost`` (microseconds), ``predicted_condition`` (estimated
    amplification of relative errors), ``status`` ("ok" or "no_certified_method"), and for parameter shifts
    ``anchor``, ``anchor_shift``, ``direction``. ``explain()`` is the readable form, ``execute()``/``replay()`` run
    the route, ``to_dict()`` is a JSON-able record."""

    def __init__(self, target, spec, digits, goal, method, allow, certified, path, anchor, candidates, chosen,
                 warnings=(), cached=False, signature=None, prefactor=None):
        self.target = target
        self.spec = spec
        self.digits = digits
        self.goal = goal
        self.requested_method = method
        self.allow = allow
        self.certified = certified
        self.path = path
        self.anchor_request = anchor
        self.candidates = candidates
        self.chosen = chosen
        self.warnings = list(warnings)
        self.cached = cached
        self.signature = signature
        self.crosscheck = False
        self.failures = []            # routes that failed at run time (execute() then used the next best)
        self.planning_us = None       # measured planning time (hyper_plan sets it)
        self.executed = None

    # ---- HGE-style properties
    @property
    def status(self) -> str:
        return "ok" if self.chosen is not None else "no_certified_method"

    @property
    def method(self):
        return self.chosen.method if self.chosen else None

    @property
    def nodes(self) -> list:
        return list(self.chosen.nodes) if self.chosen else []

    @property
    def edges(self) -> list:
        ns = self.nodes
        return [(i, i + 1, ns[i + 1].identity or ns[i + 1].kind) for i in range(len(ns) - 1)]

    @property
    def estimated_cost(self) -> float:
        return self.chosen.cost if self.chosen else math.inf

    @property
    def predicted_condition(self) -> float:
        """Estimated amplification of relative errors by the representation (for a parameter recurrence: the
        forward transfer-matrix condition, i.e. how unstable naive forward propagation would be - the chosen
        direction avoids it); ``predicted_digits_lost`` is the loss of the chosen route itself."""
        if not self.chosen:
            return math.inf
        fc = self.chosen.params.get("forward_condition")
        return float(fc) if fc is not None else 10.0 ** self.chosen.condition

    @property
    def predicted_digits_lost(self) -> float:
        return self.chosen.condition if self.chosen else math.inf

    @property
    def trust(self):
        return self.chosen.trust if self.chosen else None

    @property
    def anchor(self):
        return self.chosen.params.get("anchor_expr") if self.chosen else None

    @property
    def anchor_shift(self):
        return self.chosen.params.get("anchor_shift") if self.chosen else None

    @property
    def direction(self):
        return self.chosen.params.get("direction") if self.chosen else None

    @property
    def avoids_parameter_poles(self) -> bool:
        if not self.chosen:
            return False
        return bool(self.chosen.params.get("avoids_poles", True))

    @property
    def no_unhandled_singular_step(self) -> bool:
        if not self.chosen:
            return False
        return bool(self.chosen.params.get("no_singular_step", True))

    def anchor_satisfies(self, condition: str) -> bool:
        """Test a chain of inequalities such as "Re(c) > Re(b) > 0" at the anchor parameters (2F1: a, b, c in Euler
        order, the integral over t^(b-1); 1F1: a, b; pFq: a1.., b1..)."""
        names = self.chosen.params.get("anchor_names") if self.chosen else None
        if not names:
            return False
        return _check_condition(condition, names)

    # ---- running
    def execute(self, digits: int | None = None, crosscheck: bool | None = None):
        """Run the chosen route: a HyperResult (raises NoCertifiedMethod when no route was found)."""
        return _execute(self, digits if digits is not None else self.digits,
                        self.crosscheck if crosscheck is None else crosscheck)

    def replay(self, digits: int | None = None):
        """Re-execute exactly the recorded route (same method and parameters) - plans are replayable."""
        return self.execute(digits)

    def to_dict(self) -> dict:
        def cand(c):
            return dict(method=c.method, status=c.status, reason=c.reason, cost_us=c.cost, digits_lost=c.condition,
                        trust=c.trust, nodes=[n.text for n in c.nodes],
                        params={k: str(v) for k, v in c.params.items() if not k.startswith("_")})
        return dict(target=api.to_text(self.target), digits=self.digits, goal=self.goal,
                    method=self.requested_method, allow=list(self.allow) if self.allow else None,
                    certified=self.certified, path=str(self.path) if self.path is not None else None,
                    chosen=cand(self.chosen) if self.chosen else None,
                    candidates=[cand(c) for c in self.candidates], signature=str(self.signature),
                    cached=self.cached)

    def explain(self) -> str:
        head = (f"plan for {api.to_text(self.target)}: {self.digits} digits, goal={self.goal}, "
                f"method={self.requested_method}" + (f", allow={list(self.allow)}" if self.allow else "")
                + ("" if self.certified else ", certified=False")
                + (f", path={self.path}" if self.path is not None else ""))
        lines = [head]
        if self.cached:
            lines.append(f"(the method of a cached plan with the same signature {self.signature} was reused)")
        if self.chosen is None:
            lines.append("no route delivers the requested evidence:")
        else:
            c = self.chosen
            lines.append(f"chosen: {c.method} - predicted cost {_fmt_cost(c.cost)}, digits lost ~{c.condition:.1f}, "
                         f"trust {c.trust}" + (f"; direction {self.direction}" if self.direction else ""))
            if c.reason:
                lines.append(f"  why: {c.reason}")
            for i, n in enumerate(c.nodes):
                lines.append(f"  {i + 1}. {n.describe()}")
        alts = [x for x in self.candidates if x is not self.chosen]
        if alts:
            lines.append("alternatives:")
            for x in alts:
                cost = _fmt_cost(x.cost) + (" (lower bound)" if x.lower_bound else "")
                extra = f", cost {cost}" if math.isfinite(x.cost) else ""
                lines.append(f"  - {x.method}: {x.status}{extra}: {x.reason}")
        if self.failures:
            lines.append("run time: " + "; ".join(self.failures) +
                         (f" -> executed {self.executed.method} instead" if self.executed is not None else ""))
        if self.warnings:
            lines.append("warnings: " + ", ".join(self.warnings))
        return "\n".join(lines)

    def __repr__(self):
        return (f"Plan({api.to_text(self.target)}: {self.method or 'none'}, cost {_fmt_cost(self.estimated_cost)}, "
                f"{self.status})")


def _check_condition(cond: str, names: dict) -> bool:
    import re
    parts = re.split(r"(>=|<=|>|<)", cond.replace(" ", ""))
    vals = []
    for t in parts[0::2]:
        m = re.fullmatch(r"(Re|Im)\((\w+)\)", t)
        if m:
            v = complex(names[m.group(2)])
            vals.append(v.real if m.group(1) == "Re" else v.imag)
        elif t in names:
            v = complex(names[t])
            if abs(v.imag) > 1e-300:
                return False
            vals.append(v.real)
        else:
            vals.append(float(Fraction(t)))
    ops = parts[1::2]
    for (x, y), op in zip(zip(vals, vals[1:]), ops):
        ok = {">": x > y, "<": x < y, ">=": x >= y, "<=": x <= y}[op]
        if not ok:
            return False
    return True


@dataclass
class RecurrenceCase:
    """A parameter-recurrence benchmark: ``target`` (a head), the anchors F(target + anchor_shift) and
    F(target + anchor_shift + direction), the recurrence ``direction`` and its length ``N``."""

    name: str
    target: Expr
    anchor_shift: tuple
    direction: tuple
    N: int
    note: str = ""

    def reference(self, digits: int = 300):
        """An independent high-precision value (mpmath at ``digits``, the hypergeometric series)."""
        from .declare import as_family
        return as_family(self.target).numeric(dps=digits)


def recurrent_hypergeom_case(name: str = "minimal_solution") -> RecurrenceCase:
    """The HGE §12.5 recurrence fixtures: ``"minimal_solution"`` - y(n) = 2F1(1/3, 1/2; 3/4 + n; 1/10), n = 120,
    anchors at n = 0, 1: the characteristic roots are 1 and (z - 1)/z = -9, the wanted solution is minimal and naive
    forward recurrence loses about 114 digits; ``"dominant_solution"`` - y(n) = 2F1(1/3 + n, 1/2; 3/4; 1/2),
    n = 60 (forward recurrence is stable)."""
    R = api.rational
    if name == "minimal_solution":
        return RecurrenceCase(name, api.hypergeometric2F1(R(1, 3), R(1, 2), R(3, 4) + 120, R(1, 10)), (0, 0, -120),
                              (0, 0, 1), 120, "c-direction at z = 1/10: minimal solution (Olver/Miller needed)")
    if name == "dominant_solution":
        return RecurrenceCase(name, api.hypergeometric2F1(R(1, 3) + 60, R(1, 2), R(3, 4), R(1, 2)), (-60, 0, 0),
                              (1, 0, 0), 60, "a-direction at z = 1/2: dominant solution (forward is stable)")
    raise ValueError("cases: 'minimal_solution', 'dominant_solution'")


# ============================================================================================== target analysis


@dataclass
class _Target:
    head: Expr
    spec: HyperSpec
    kind: str          # "pfq" or "u"
    p: int
    q: int
    reg: bool
    a: list
    b: list
    z: Expr
    zq: object         # QQi or None
    zc: complex
    term: object       # terminating degree or None

    @property
    def rank(self) -> int:
        return 2 if self.kind == "u" else max(self.p, self.q + 1)

    def name(self) -> str:
        return api.to_text(self.head)


def _cx(e) -> complex:
    q = qqi(e)
    if q is not None:
        return complex(q)
    return complex(api.evaluate(e, backend="arb", digits=20))


def _analyse(head) -> _Target:
    spec = hyper_spec(head)
    if spec.z is None:
        raise UnsupportedDomainError("the head needs an argument")
    for x in (*spec.a, *spec.b, spec.z):
        if api.free_symbols(api._as_expr(x)):
            raise UnsupportedDomainError(f"hyper_plan needs numerical parameters and argument: {api.to_text(head)}",
                                         hint="substitute values (substitutions=...) or give z=...")
    z = api._as_expr(spec.z)
    a, b = [api._as_expr(x) for x in spec.a], [api._as_expr(x) for x in spec.b]
    term = None
    if spec.kind == "pfq":
        ns = []
        for x in a:
            q = qqi(x)
            if q is not None and q.im == 0 and q.re.denominator == 1 and q.re <= 0:
                ns.append(int(-q.re))
        term = min(ns) if ns else None
    return _Target(head, spec, spec.kind, len(a), len(b), spec.regularized, a, b, z, qqi(z), _cx(z), term)


def _int(x):
    q = qqi(x)
    if q is not None and q.im == 0 and q.re.denominator == 1:
        return int(q.re)
    return None


def _pole_check(T: _Target):
    """Raise ParameterPole at a genuine lower-parameter pole of the ordinary function (the series reaches the
    pole before it terminates) - the same decision as the C++ evaluator."""
    if T.kind != "pfq" or T.reg:
        return
    for bj in T.b:
        m = _int(bj)
        if m is not None and m <= 0 and (T.term is None or T.term > -m):
            raise ParameterPole(f"{T.name()}: the lower parameter {api.to_text(bj)} is a pole of the ordinary "
                                "function", data={"lower": api.to_text(bj)},
                                hint="use the regularized form (finite there) or hyper_laurent")


def _singular_points(T: _Target) -> list:
    if T.kind == "u":
        return [0j]
    if T.p == T.q + 1:
        return [0j, 1 + 0j]
    return [0j]


def _resonance(T: _Target) -> dict:
    out = {}
    if T.kind == "pfq" and (T.p, T.q) == (2, 1):
        a, b = T.a
        c = T.b[0]
        for name, d in (("c-a-b", c - a - b), ("a-b", a - b), ("c", c)):
            out[name] = _int(api.expand(d))
    return out


def _region(T: _Target) -> str:
    z = T.zc
    r = abs(z)
    if T.kind == "u":
        band = "small" if r < 2 else ("mid" if r < 30 else "large")
        return f"U:{band}:{'right' if z.real > 0 else 'left'}" + (":cut" if z.imag == 0 and z.real <= 0 else "")
    if T.term is not None:
        return f"terminating:{min(T.term, 200) // 20}"
    if T.p <= T.q:
        return f"entire:{int(math.log(1 + r, 4))}"
    if T.p > T.q + 1:
        return "divergent"
    if T.zq is not None and T.zq == QQi(1):
        return "one"
    tag = ("disk" if r < 0.75 else "disk_edge" if r < 1 else "near1" if abs(1 - z) < 0.25 else
           "far" if r > 8 else "annulus") + (":cut" if z.imag == 0 and z.real > 1 else "")
    if (T.p, T.q) == (2, 1):
        ws = {"z": r, "1-z": abs(1 - z), "1/z": 1 / r if r else math.inf,
              "1/(1-z)": 1 / abs(1 - z) if z != 1 else math.inf,
              "z/(z-1)": abs(z / (z - 1)) if z != 1 else math.inf, "1-1/z": abs(1 - 1 / z) if r else math.inf}
        tag += ":" + min(ws, key=lambda k: (round(ws[k], 1), k))
    return tag


def _signature(T: _Target, ctx) -> tuple:
    res = tuple(sorted((k, v is not None) for k, v in _resonance(T).items()))
    lowpole = tuple(_int(x) is not None and _int(x) <= 0 for x in T.b)
    return (T.kind, T.p, T.q, T.reg, _region(T), res, lowpole, -(-ctx.digits // 10), ctx.goal, ctx.method,
            tuple(sorted(ctx.allow)) if ctx.allow else None, ctx.certified, ctx.path is not None,
            str(ctx.anchor) if not isinstance(ctx.anchor, str) else ctx.anchor, ctx.summation, str(ctx.direction))


# ============================================================================================== context


@dataclass
class _Ctx:
    digits: int
    goal: str
    method: str
    allow: tuple | None
    certified: bool
    path: object
    anchor: object
    crosscheck: bool = False
    hint: dict | None = None
    summation: str | None = None
    direction: object = None

    def allowed(self, m: str) -> bool:
        if self.method != "auto" and m != self.method:
            return False
        if self.allow and m not in self.allow:
            return False
        return True

    def excluded_reason(self, m: str) -> str:
        if self.method != "auto" and m != self.method:
            return f"not requested (method={self.method!r})"
        return f"not in allow={list(self.allow)}"


def _goal_factor(ctx, method: str, c=None) -> float:
    if ctx.goal == "symbolic_relation" and (method not in _RELATION_METHODS or
                                            (c is not None and c.params.get("mode") == "none")):
        return 1e6
    if ctx.goal == "continuation" and method != "transport":
        return 1e6
    return 1.0


def _score(c: Candidate, ctx) -> float:
    return c.cost * _TRUST_PENALTY.get(c.trust, 50.0) * (1 + max(c.condition, 0) / max(ctx.digits, 1)) * \
        _goal_factor(ctx, c.method, c)


# ============================================================================================== cost model
# Predicted costs in microseconds (deterministic formulas; calibrated against measurements on an M-series Mac,
# see docs/plan-hypergeometric.md "Status HG-07"). Only the ranking matters for the plan.


def _arb_ok(T: _Target):
    if T.kind == "u":
        if T.zc == 0:
            return False, "U(a, b, 0) is the singular point of U"
        return True, ""
    if T.term is not None:
        return True, ""
    if T.p <= T.q or (T.p, T.q) in ((1, 0), (2, 1)):
        return True, ""
    if T.p > T.q + 1:
        return False, f"{T.p}F{T.q} with p > q + 1 diverges (no value without a summation prescription, HG4)"
    if abs(T.zc) < 1:
        return True, ""
    return False, (f"Arb's {T.p}F{T.q} series needs |z| < 1; the continuation of q+1Fq is not in Arb (the head "
                   "raises NoCertifiedMethod)")


def _param_scale(T: _Target) -> float:
    m = max([abs(_cx(x)) for x in (*T.a, *T.b)] + [1.0])
    return 1 + m / 60


def _arb_cost(T: _Target, d: int) -> float:
    return 50 + _arb_cost0(T, d)      # + the conversion of Arb's ball to an exact enclosure (measured ~50 us)


def _arb_cost0(T: _Target, d: int) -> float:
    z = T.zc
    r = abs(z)
    if T.kind == "u":
        return (12 + 0.25 * d) * (1.5 if r > 2 else 1.0) * _param_scale(T)
    if T.term is not None:
        return 8 + T.term * (T.p + T.q + 1) * 0.1 * (1 + d / 100)
    if (T.p, T.q) == (2, 1):
        f = 1.0 if r < 0.75 else 2.5
        if abs(1 - z) < 0.25:
            f = 3.0
        return (18 + 0.4 * d) * f * _param_scale(T)
    if (T.p, T.q) == (1, 0):
        return 15 + 0.2 * d
    k = T.q + 1 - T.p
    if k > 0:              # entire: Arb's series (and asymptotics for large |z|) are cheap
        n = d * 2.3 / k + (r ** (1 / k)) * 2.7 + 5
        return (6 + n * (T.p + T.q + 1) * 0.03 * (1 + d / 100)) * _param_scale(T)
    if r >= 1:
        return math.inf
    n = (d * 2.303 + 5) / max(1e-9, -math.log(r)) if r > 0 else 1
    # measured: linear for short series, ~ n^1.5 for the long ones near |z| = 1 (0.95 .. 0.999)
    per = max(n * 0.06, 0.00075 * n ** 1.5) * (T.p + T.q + 1)
    return (10 + per * (1 + d / 50)) * _param_scale(T)


def _transport_points(T: _Target, path) -> list:
    """The principal path (or the given one) as complex points, starting at the root."""
    if path is not None:
        return [complex(p) for p in path.points]
    z = T.zc
    if T.kind == "u":
        if z.imag == 0 and z.real <= 0:
            return [1 + 0j, 1j, z]
        return [1 + 0j, z]
    if T.p == T.q + 1 and z.imag == 0 and z.real > 1:
        return [0j, 1 - 0.5j, z]
    return [0j, z]


def _transport_steps(T: _Target, pts: list) -> int:
    sing = _singular_points(T)
    steps = 0
    start = pts[0]
    if T.kind == "pfq" and abs(start) == 0 and len(pts) > 1:
        R = 1.0 if T.p == T.q + 1 else 2.0
        d1 = pts[1] - start
        e = start + d1 * min(1.0, 0.5 * R / abs(d1)) if abs(d1) else start
        pts = [e] + pts[1:] if abs(e - pts[1]) > 1e-15 else pts[1:]
        steps = 1
    for p0, p1 in zip(pts, pts[1:]):
        pos = p0
        while steps < 100000:
            rem = abs(p1 - pos)
            if rem < 1e-12:
                break
            dmin = min(abs(pos - s) for s in sing)
            adv = min(0.5 * dmin, rem) if dmin > 0 else rem
            pos = pos + (p1 - pos) * (adv / rem)
            steps += 1
    return steps


_RANK_FACTOR = {1: 0.4, 2: 1.0, 3: 2.55, 4: 10.3, 5: 45.3}


def _transport_cost(T: _Target, d: int, path=None) -> float:
    """Least-squares fit (log space) on 102 uncached transports (2026-10-26; 1F1, 2F1, 3F2, 4F3, 5F4 at 11 points
    from |z| = 1/2 to 20 incl. 0.9, 0.99, 0.999, 1.01 - i/10, 30 and 80 digits; tests/benchmarks/hypergeom_bench.py
    h_cost): 86 % of the predictions within a factor 2 of the measured time, 96 % within 3 (the previous formula:
    48 % within 2, range 0.16 .. 7.2; near z = 1 it over-predicted 3F2 by 2.4 - 2.9). Cost per rank measured, not a
    power law (the jet recurrences and the matrix products jump at rank 4); the local Frobenius evaluation alone
    (no Taylor step) and the entire functions (one finite singular point) are cheaper."""
    pts = _transport_points(T, path)
    steps = _transport_steps(T, pts)
    rf = _RANK_FACTOR.get(T.rank) or 45.3 * (T.rank / 5) ** 8
    cost = 5.36 * (steps + 1) ** 1.832 * (d + 20) ** 0.991 * rf
    if T.kind == "pfq" and T.p <= T.q:
        cost *= 0.435
    if steps <= 1:
        cost *= 0.437
    return 60 + cost


def _u_recessive_loss(T: _Target) -> float:
    """Digits lost by transporting U (recessive as Re z -> +oo: U ~ z^(-a), the other solution ~ e^z z^(a-b))
    from its root z = 1 to z: about (Re z - 1)/ln 10."""
    return max(0.0, (T.zc.real - 1) / math.log(10))


# ============================================================================================== candidates


def _cand_arb(T: _Target, ctx, budget) -> Candidate:
    from .numeric import _head_step
    if ctx.path is not None:
        return Candidate("arb_direct", "not_applicable", _SHEET_MSG)
    ok, why = _arb_ok(T)
    if not ok:
        return Candidate("arb_direct", "not_applicable", why)
    cost = _arb_cost(T, ctx.digits)
    node = PlanNode("evaluate", _head_step(T.head),
                    identity="Arb (Johansson, ACM TOMS 45, 2019): series, transformations or asymptotics chosen "
                             "inside Arb, every truncation bounded",
                    assumptions=("numerical parameters", "exact-integer-difference flags decided exactly"),
                    branch="principal values (Mathematica's cuts)", cost=cost)
    return Candidate("arb_direct", cost=cost, trust="numerically_enclosed", nodes=[node],
                     reason="Arb covers this regime with a certified ball (plan decision 2: Arb first)")


def _closed_form(T: _Target):
    from . import special
    out, rules = special.simplify(T.head, explain=True)
    if out == T.head:
        return None, []
    from .numeric import _heads
    if _heads(out):
        return None, []
    return out, rules


def _cand_special(T: _Target, ctx, budget) -> Candidate:
    if ctx.path is not None:
        return Candidate("special_case", "not_applicable", _SHEET_MSG)
    lb = 250 + 30
    favoured = ctx.goal == "symbolic_relation" or ctx.method == "special_case"
    c = Candidate("special_case", cost=lb, trust="numerically_enclosed", lower_bound=True)
    if not favoured and _score(c, ctx) >= budget:
        c.status, c.reason = "pruned", "hyper_simplify costs more than the best route (not tried)"
        return c
    try:
        out, rules = _closed_form(T)
    except Exception as exc:  # noqa: BLE001
        return Candidate("special_case", "not_applicable", f"hyper_simplify failed: {exc}")
    if out is None:
        return Candidate("special_case", "not_applicable", "no special-case rule applies (hyper_simplify leaves a "
                                                           "hypergeometric head)")
    names = [r for _, rs in rules for r in rs]
    from .special import RULES
    ident = "; ".join(RULES.get(r, r) for r in names) or "special case"
    node = PlanNode("closed_form", f"{T.name()} = {api.to_text(out)}", identity=ident,
                    assumptions=("each rule's precondition decided on the exact parameters",),
                    branch="principal branches (rules checked on the cuts)", cost=lb)
    node2 = PlanNode("evaluate", f"Arb evaluation of the closed form", cost=30)
    return Candidate("special_case", cost=lb, trust="numerically_enclosed", nodes=[node, node2],
                     params={"closed": out, "rules": names},
                     reason="exact closed form (symbolically certified relation), value by Arb")


def _cand_transformation(T: _Target, ctx, budget) -> Candidate:
    if not (T.kind == "pfq" and (T.p, T.q) == (2, 1)):
        return Candidate("transformation", "not_applicable", "the transformation graph is for 2F1")
    if ctx.path is not None:
        return Candidate("transformation", "not_applicable", _SHEET_MSG)
    if T.zq is None:
        return Candidate("transformation", "not_applicable", "needs an exact (Gaussian) rational argument")
    if T.reg and _int(T.b[0]) is not None and _int(T.b[0]) <= 0:
        return Candidate("transformation", "not_applicable", "regularized 2F1 at a lower pole: the shifted series "
                                                             "(arb_direct) applies")
    if T.term is not None:
        return Candidate("transformation", "not_applicable", "terminating series (a polynomial; arb_direct sums it)")
    lb = (120 + 0.6 * ctx.digits) * _param_scale(T)
    favoured = ctx.method == "transformation" or (ctx.allow and "arb_direct" not in ctx.allow) or \
        ctx.goal == "symbolic_relation"
    c = Candidate("transformation", cost=lb, trust="numerically_enclosed", lower_bound=True)
    if not favoured and _score(c, ctx) >= budget:
        c.status, c.reason = "pruned", ("the transformed series cost at least as much as the best route (Arb's own "
                                        "2F1 already picks a transformation internally)")
        return c
    from .transform import TRANSFORMATIONS, Representation, choose_2f1_representation
    a, b = T.a
    cc = T.b[0]
    hint = (ctx.hint or {}).get("edge")
    if hint:
        Tr = TRANSFORMATIONS[hint]
        w = complex(Tr.w(T.zc))
        if abs(w) < 0.95 and not Tr.resonant(a, b, cc):
            rep = Representation(hint, w, 2 * (ctx.digits / max(1e-9, -math.log10(abs(w))) if abs(w) else 1), [])
        else:
            rep = choose_2f1_representation(a, b, cc, T.zq, ctx.digits)
    else:
        rep = choose_2f1_representation(a, b, cc, T.zq, ctx.digits)
    if rep.method == "transport":
        res = [x for x in rep.candidates if str(x[5]).startswith("resonant")]
        why = ("every fast edge is resonant (" + ", ".join(f"{x[0]}: {x[5]}" for x in res) +
               "): the combined limit is needed (resonant_limit)") if res else \
            "no transformed argument has |w| < 0.95 (near exp(+-i pi/3)): ODE transport instead"
        return Candidate("transformation", "not_applicable", why)
    Tr = TRANSFORMATIONS[rep.method]
    lost = 0.0
    for x in rep.candidates:
        if x[0] == rep.method:
            lost = x[3]
    cost = (80 + rep.cost * 1.2) * _param_scale(T)
    terms = Tr.terms(a, b, cc)
    nodes = [PlanNode("transform", f"2F1 -> {len(terms)} series in w = {Tr.w_text} (|w| = {abs(rep.w):.3g})",
                      identity=f"DLMF {Tr.dlmf} ({Tr.name})", assumptions=(Tr.region,) +
                      ((f"not resonant: {Tr.resonance_text} fails",) if Tr.resonance_text else ()),
                      branch="principal powers of the branch factors; continuous from below on z > 1; local "
                             f"monodromy around {Tr.vanishes_at}: "
                             f"{[api.to_text(p) for p in Tr.branch_action(a, b, cc)]}",
                      cost=cost, condition=lost)]
    for t in terms:
        nodes.append(PlanNode("series", t.describe(), identity="Arb series with a certified tail bound (|w| < 1)"))
    others = "; ".join(f"{x[0]} |w|={x[1]:.2g}" + (f" ({x[5]})" if x[5] else "") for x in rep.candidates
                       if x[0] != rep.method)
    return Candidate("transformation", cost=cost, condition=lost, trust="numerically_enclosed", nodes=nodes,
                     params={"edge": rep.method}, reason=f"cheapest transformation edge; others: {others}")


def _cand_transport(T: _Target, ctx, budget) -> Candidate:
    if T.kind == "pfq" and T.p > T.q + 1:
        return Candidate("transport", "not_applicable", "divergent pFq (p > q + 1): the ODE has an irregular "
                                                        "singularity at 0, no analytic germ")
    if T.zq is None:
        return Candidate("transport", "not_applicable", "transport needs an exact (Gaussian) rational point")
    if T.kind == "pfq":
        for bj in T.b:
            m = _int(bj)
            if not T.reg and m is not None and m <= 0:
                return Candidate("transport", "not_applicable", "a lower parameter at a pole, the series terminating "
                                                                "before it: the polynomial (arb_direct sums it)")
            if T.reg and m is not None and m <= 0:
                return Candidate("transport", "not_applicable", "regularized pFq at a lower pole: the root is not the "
                                                                "exponent-0 series (arb_direct's shifted series)")
        if T.p == T.q + 1 and T.zq == QQi(1) and ctx.path is None:
            return Candidate("transport", "not_applicable", "z = 1 is a singular point (connection_value)")
    if T.kind == "u":
        if T.zq == QQi(0):
            return Candidate("transport", "not_applicable", "z = 0 is the singular point of U")
        if ctx.path is None:
            loss = _u_recessive_loss(T)
            why = ("the principal germ of U is Arb's value at the point itself (germ.py): U is the recessive "
                   "solution as Re z -> +oo (U ~ z^(-a), the other Kummer solution ~ e^z z^(a-b)), so transporting it "
                   f"from its root z = 1 would amplify errors by ~e^(Re z - 1) (~{loss:.0f} digits here); "
                   "Arb (acb_hypgeom_u, asymptotic series with a certified bound at large |z|) or the DLMF 13.7 "
                   "expansion is used instead")
            return Candidate("transport", "rejected", why, condition=loss)
    path = ctx.path
    cost = _transport_cost(T, ctx.digits, path)
    loss = 0.0
    pts = _transport_points(T, path)
    nodes = []
    if T.kind == "pfq":
        nodes.append(PlanNode("root", "the series at 0 (exponent-0 element of the Frobenius basis at 0), certified "
                                      "tail",
                              identity="F is the analytic solution at 0 normalised by F(0) = 1 (regularized: "
                                       "1/prod Gamma(b))"))
    else:
        nodes.append(PlanNode("root", "U's jet at z = 1 by Arb (acb_hypgeom_u)", identity="U is fixed by its jet at "
                                                                                          "an ordinary point"))
    where = " -> ".join(f"{p.real:.4g}{p.imag:+.4g}i" for p in pts)
    br = ("the given path (its homotopy class is the sheet)" if path is not None else
          "the principal path (segment from the root; below z = 1 for z on the cut z > 1, above 0 for U on its cut)")
    nodes.append(PlanNode("transport", f"certified Taylor transport of the jet along {where}",
                          identity="the hypergeometric ODE (theta-form) - NumGfun-style steps with majorant tail "
                                   "bounds (cpp/holonomic)",
                          assumptions=("the path avoids the singular points",), branch=br, cost=cost, condition=loss))
    return Candidate("transport", cost=cost, condition=loss, trust="numerically_enclosed", nodes=nodes,
                     params={"path": path}, reason="certified ODE continuation (germ)")


def _u_bound_terms(a: complex, b: complex, z: complex, d: int):
    """(n, bound/|z^-a|) minimising Olver's DLMF 13.7.5 bound for U's expansion, or None outside its region."""
    th = cmath.phase(z)
    sig = abs(b - 2 * a) / abs(z)
    if abs(th) > math.pi / 2 or sig > 0.5:
        return None
    alpha = 1 / (1 - sig)
    rho = abs(2 * a * a - 2 * a * b + b) / 2 + sig * (1 + sig / 4) / (1 - sig) ** 2
    lt = 0.0
    best = None
    target = -(d + 3) * math.log(10)
    for n in range(0, 4000):
        # log |(a)_n (a-b+1)_n / (n! z^n)|
        if n:
            lt += math.log(max(abs(a + n - 1), 1e-300)) + math.log(max(abs(a - b + n), 1e-300)) - math.log(n) - \
                math.log(abs(z))
        lb = math.log(2 * alpha) + lt + 2 * alpha * rho / abs(z)
        if best is None or lb < best[1]:
            best = (n, lb)
        if lb < target:
            return n, lb
        if n > 10 and best[0] < n - 20:
            break
    return None


def _expansion_terms(T: _Target, limit, d: int) -> int:
    ratio = 1 / abs(T.zc) if limit == "infinity" else abs(1 - T.zc)
    if ratio <= 0:
        return 4 + 2 * T.rank
    return int(math.ceil((d + 8) / max(0.05, -math.log10(ratio)))) + 6 + 2 * T.rank


_ASYM_CACHE: "OrderedDict" = OrderedDict()


def _asym_cached(spec: HyperSpec, limit, terms: int, digits: int, direction: float = 0.0):
    key = (spec.key(), str(limit), terms, digits, round(direction, 6) if spec.kind == "u" else 0)
    hit = _ASYM_CACHE.get(key)
    if hit is not None:
        _ASYM_CACHE.move_to_end(key)
        return hit
    from .asymptotics import hyper_asymptotic
    var = api.symbol("hgzvar")
    F = spec.head(var)
    A = hyper_asymptotic(F, var, limit=limit, direction=direction, terms=terms, digits=digits)
    _ASYM_CACHE[key] = (A, var)
    if len(_ASYM_CACHE) > 64:
        _ASYM_CACHE.popitem(last=False)
    return A, var


def _constants_cached(spec: HyperSpec, limit) -> bool:
    return any(k[0] == spec.key() and k[1] == str(limit) for k in _ASYM_CACHE)


def _cand_asymptotic(T: _Target, ctx, budget) -> Candidate:
    if ctx.path is not None:
        return Candidate("asymptotic", "not_applicable", "expansions are given on the principal sheet (a path: "
                                                         "transport)")
    if T.zq is None:
        return Candidate("asymptotic", "not_applicable", "needs an exact (Gaussian) rational argument")
    d = ctx.digits
    if T.kind == "u":
        a, b = _cx(T.a[0]), _cx(T.b[0])
        nb = _u_bound_terms(a, b, T.zc, d)
        if nb is None:
            trust, n = "heuristic", 0
            why = ("no certified remainder here (Olver's bound DLMF 13.7.5 needs |ph z| <= pi/2, |z| >= 2|b - 2a| and "
                   f"must reach 10^-{d}); only the first omitted term as an estimate")
            if ctx.certified:
                return Candidate("asymptotic", "rejected", why, trust="heuristic")
            n = max(4, min(60, int(abs(T.zc))))
        else:
            n = max(1, nb[0])
            trust, why = "numerically_enclosed", (f"DLMF 13.7.3 with Olver's remainder bound 13.7.5: {n} terms reach "
                                                  f"10^-{d} (certified enclosure)")
        cost = 150 + 22 * n
        node = PlanNode("expansion", f"U(a, b, z) ~ z^(-a) sum_(s<{n}) (a)_s (a-b+1)_s/s! (-z)^(-s), summed by Arb",
                        identity="DLMF 13.7.3; remainder DLMF 13.7.5 (Olver)" if trust != "heuristic" else
                        "DLMF 13.7.3 (first omitted term as an estimate)",
                        assumptions=("|ph z| <= pi/2, |z| >= 2|b - 2a| for the bound",), branch="principal z^(-a)",
                        cost=cost)
        return Candidate("asymptotic", cost=cost, trust=trust, nodes=[node], params={"terms": n, "limit": "infinity"},
                         reason=why)
    if T.p == 1 and T.q == 1:
        if ctx.certified:
            return Candidate("asymptotic", "rejected", "Kummer M's expansion has no proved remainder here "
                                                       "(heuristic only)", trust="heuristic")
        return Candidate("asymptotic", "not_applicable", "use arb_direct for 1F1 (Arb's asymptotic series is bounded)")
    if not (T.kind == "pfq" and T.p == T.q + 1 and T.p >= 2):
        return Candidate("asymptotic", "not_applicable", "expansions at infinity: q+1Fq and Kummer U")
    if T.term is not None:
        return Candidate("asymptotic", "not_applicable", "terminating series (a polynomial; arb_direct sums it)")
    if T.reg:
        return Candidate("asymptotic", "not_applicable", "expansions of the ordinary function (the regularized form "
                                                         "is F / prod Gamma(b); arb_direct or transport)")
    r = abs(T.zc)
    if r < 2:
        return Candidate("asymptotic", "not_applicable", f"|z| = {r:.3g} < 2: the expansion at infinity converges "
                                                         "too slowly here")
    n = _expansion_terms(T, "infinity", d)
    have = _constants_cached(T.spec, "infinity")
    # the connection 0 -> infinity (local Frobenius bases at both ends): ~4x a transport to z = -2 (measured)
    const_cost = 0.0 if have else 4 * _transport_cost(_far_target(T), d + 10)
    cost = 120 + const_cost + n * T.rank * 28 * (1 + d / 150)
    nodes = [PlanNode("connection", "constants C_j of F in the canonical Frobenius basis at infinity, by certified "
                                    "transport 0 -> infinity along the negative real axis" +
                      (" (cached)" if have else ""),
                      identity="connection matrix of the hypergeometric ODE (cpp/holonomic)",
                      branch="(-z)^(-a_i) principal on |ph(-z)| < pi; limit from below on z > 1", cost=const_cost),
             PlanNode("expansion", f"F = sum_j C_j (-z)^(-a_j) sum_(n<{n}) u_n z^(-n) (with logarithms at resonance), "
                                   "summed by Arb, plus the kernel's certified tail majorant",
                      identity="convergent expansion at the regular singular point infinity (|z| > 1)", cost=cost)]
    return Candidate("asymptotic", cost=cost, trust="numerically_enclosed", nodes=nodes,
                     params={"terms": n, "limit": "infinity"},
                     reason="convergent expansion at infinity with certified constants and remainder")


def _far_target(T: _Target) -> _Target:
    """A stand-in target at z = -2 (where the default connection path to infinity runs)."""
    return _Target(T.head, T.spec, T.kind, T.p, T.q, T.reg, T.a, T.b, number(-2), QQi(-2), -2 + 0j, T.term)


def _cand_resonant(T: _Target, ctx, budget) -> Candidate:
    if not (T.kind == "pfq" and (T.p, T.q) == (2, 1)) or T.reg:
        return Candidate("resonant_limit", "not_applicable", "resonant limits are implemented for the ordinary 2F1")
    if ctx.path is not None or T.zq is None:
        return Candidate("resonant_limit", "not_applicable", "principal sheet, exact argument only")
    res = _resonance(T)
    z = T.zc
    if T.term is not None:
        return Candidate("resonant_limit", "not_applicable", "terminating series")
    if z == 1:
        return Candidate("resonant_limit", "not_applicable", "z = 1 itself: Gauss's sum (arb_direct) or "
                                                             "connection_value")
    if res.get("c-a-b") is not None and abs(1 - z) < 0.8:
        limit, m, what = 1, res["c-a-b"], "c - a - b"
    elif res.get("a-b") is not None and abs(z) > 1.25:
        limit, m, what = "infinity", res["a-b"], "a - b"
    else:
        why = []
        if res.get("c-a-b") is None and res.get("a-b") is None:
            why.append("not resonant (c - a - b and a - b are not integers)")
        else:
            why.append("z is not in the convergence region of the resonant expansion (|1 - z| < 0.8 at 1, |z| > 1.25 "
                       "at infinity)")
        return Candidate("resonant_limit", "not_applicable", "; ".join(why))
    d = ctx.digits
    n = _expansion_terms(T, limit, d)
    have = _constants_cached(T.spec, limit)
    far = _far_target(T) if limit == "infinity" else _Target(T.head, T.spec, T.kind, T.p, T.q, T.reg, T.a, T.b,
                                                             api.rational(1, 2), QQi(Fraction(1, 2)), 0.5 + 0j, T.term)
    const_cost = 0.0 if have else 4 * _transport_cost(far, d + 10) + 2000
    cost = 150 + const_cost + n * 2 * 28 * (1 + d / 150)
    pt = "1" if limit == 1 else "infinity"
    nodes = [PlanNode("limit", f"the {pt} connection formula is resonant ({what} = {m}): its two coefficients are "
                               "individually singular; the whole combination is expanded in delta and its delta^0 "
                               "term (logarithmic) taken",
                      identity="poles.hyper_parameter_limit (DLMF " + ("15.8.10" if limit == 1 else "15.8.8") + ")",
                      assumptions=(f"{what} = {m} exactly",)),
             PlanNode("expansion", f"numerically: F = sum_j C_j y_j({'1 - z' if limit == 1 else '-1/z'}) in the "
                                   f"canonical log-Frobenius basis at {pt}, {n} terms, constants by certified transport"
                                   + (" (cached)" if have else ""),
                      identity="the same limit as an analytic continuation: the combined log formula equals the "
                               "Frobenius expansion with these constants",
                      branch="principal log(1 - z) / log(-z); limit from below on z > 1", cost=cost)]
    return Candidate("resonant_limit", cost=cost, trust="numerically_enclosed", nodes=nodes,
                     params={"terms": n, "limit": limit, "m": m},
                     reason=f"exact resonance {what} = {m} near z = {pt}: the combined (logarithmic) limit")


def _cand_connection(T: _Target, ctx, budget) -> Candidate:
    if not (T.kind == "pfq" and T.p == T.q + 1 and T.zq is not None and T.zq == QQi(1)) or ctx.path is not None:
        return Candidate("connection_value", "not_applicable", "only for q+1Fq exactly at z = 1")
    if T.term is not None:
        return Candidate("connection_value", "not_applicable", "terminating series (arb_direct sums it)")
    s = sum(T.b, number(0)) - sum(T.a, number(0))
    sv = _cx(api.expand(s))
    if sv.real <= 0:
        return Candidate("connection_value", "not_applicable",
                         f"Re(sum b - sum a) = {sv.real:.4g} <= 0: the series diverges at z = 1 (no finite value)")
    if T.reg:
        return Candidate("connection_value", "not_applicable", "regularized form: divide the ordinary value")
    half = _Target(T.head, T.spec, T.kind, T.p, T.q, T.reg, T.a, T.b, api.rational(1, 2), QQi(Fraction(1, 2)),
                   0.5 + 0j, T.term)
    cost = 3000 + _transport_cost(half, ctx.digits + 10)
    node = PlanNode("connection", "F(1) = the coefficient of the exponent-0 element of the Frobenius basis at 1 in "
                                  "the certified connection matrix 0 -> 1",
                    identity="F = sum_j C_j y_j(1 - z) near 1; every other element vanishes at z = 1 because "
                             "Re(sum b - sum a) > 0 and the integer exponents 1..q-1 are positive",
                    assumptions=(f"Re(sum b - sum a) = {sv.real:.4g} > 0",), branch="none (z = 1 approached inside "
                                                                                    "the disk)", cost=cost)
    return Candidate("connection_value", cost=cost, trust="numerically_enclosed", nodes=[node], params={},
                     reason="value at the regular singular point z = 1 from the certified connection matrix")


def _cand_mpmath(T: _Target, ctx, budget) -> Candidate:
    if ctx.path is not None:
        return Candidate("mpmath", "not_applicable", _SHEET_MSG, trust="heuristic")
    if T.kind == "pfq" and T.p > T.q + 1 and T.term is None:
        return Candidate("mpmath", "not_applicable", "a divergent series has no value without a stated summation "
                                                     "(HGE §12.7)", trust="heuristic")
    c = Candidate("mpmath", cost=400 + 3 * ctx.digits, trust="heuristic",
                  nodes=[PlanNode("evaluate", "mpmath's hypergeometric routines at raised working precision",
                                  identity="mpmath.hyper / hyperu (no error bound)", cost=400)],
                  reason="non-certified comparator")
    if ctx.certified:
        c.status, c.reason = "rejected", "no enclosure (trust heuristic): needs certified=False"
    return c


# ------------------------------------------------------------------------------------------- parameter shifts


def _euler_pairings(T: _Target) -> list:
    """(upper index, lower index) pairs whose Euler integral defines the function when Re b_j > Re a_i > 0."""
    out = []
    for i in range(T.p):
        for j in range(T.q):
            out.append((i, j))
    return out


def _anchor_names(T: _Target, ua: list, lb: list, pair) -> dict:
    """Names for anchor_satisfies: 2F1 in Euler order (the integral over t^(b-1): b is the paired upper
    parameter), 1F1 a, b; pFq a1.., b1.."""
    if (T.p, T.q) == (2, 1):
        i = pair[0] if pair else 1
        other = 1 - i
        return {"a": _cx(ua[other]), "b": _cx(ua[i]), "c": _cx(lb[0])}
    if (T.p, T.q) == (1, 1):
        return {"a": _cx(ua[0]), "b": _cx(lb[0])}
    d = {f"a{k + 1}": _cx(x) for k, x in enumerate(ua)}
    d.update({f"b{k + 1}": _cx(x) for k, x in enumerate(lb)})
    return d


def _shift_options(T: _Target, ctx):
    """Candidate anchor shifts (vectors added to the target parameters) with their description."""
    an = ctx.anchor
    if isinstance(an, RecurrenceCase):
        return [(tuple(an.anchor_shift), "the case's anchor", None)]
    if isinstance(an, (tuple, list)):
        return [(tuple(int(k) for k in an), "the given anchor shift", None)]
    if isinstance(an, dict):
        vec = [0] * (T.p + T.q)
        names = (["a", "b", "c"] if (T.p, T.q) == (2, 1) else
                 [f"a{k + 1}" for k in range(T.p)] + [f"b{k + 1}" for k in range(T.q)])
        for k, v in an.items():
            vec[names.index(str(k))] += int(v)
        return [(tuple(vec), "the given anchor shift", None)]
    mode = an if an in ("euler_integral", "convergent") else "auto"
    opts = []
    if mode in ("euler_integral", "auto") and T.q >= 1:
        for (i, j) in _euler_pairings(T):
            ai, bj = _cx(T.a[i]), _cx(T.b[j])
            s = 0 if ai.real > 0 else int(math.floor(-ai.real)) + 1
            t = 0 if bj.real > ai.real + s else int(math.floor(ai.real + s - bj.real)) + 1
            for ds, dt in ((0, 0), (0, 1), (1, 1)):
                vec = [0] * (T.p + T.q)
                vec[i] = s + ds
                vec[T.p + j] = t + dt
                desc = f"Euler-integral strip: Re(b{j + 1}) > Re(a{i + 1}) > 0 at the anchor"
                if (T.p, T.q) == (2, 1):
                    desc = "Euler-integral strip Re(c) > Re(b) > 0 at the anchor (Euler order: b is the integrated " \
                           "parameter)"
                opts.append((tuple(vec), desc, (i, j)))
        if not opts and mode == "euler_integral":
            return []
    if mode == "convergent" or (mode == "auto" and not opts):
        opts.append((tuple([0] * (T.p + T.q)), "convergent anchor: the target itself (Arb applies)", None))
    seen, out = set(), []
    for o in opts:
        if o[0] not in seen:
            seen.add(o[0])
            out.append(o)
    return out


def _family(T: _Target, ua, lb):
    from .declare import Family
    return Family.pfq(list(ua), list(lb), T.z, regularized=T.reg)


def _theta_values_expr(T: _Target, ua, lb, k: int) -> Expr:
    """theta^k F at the anchor (theta = z d/dz) as an expression in the heads: sum_j S(k, j) z^j D^j F with
    D^j pFq = prod (a)_j / prod (b)_j pFq(a + j; b + j) (regularized: prod (a)_j pFq~(a + j; b + j))."""
    from .system import _stirling2
    from .declare import poch
    fn = api.hypergeometricPFQRegularized if T.reg else api.hypergeometricPFQ
    if k == 0:
        return fn(list(ua), list(lb), T.z)
    out = number(0)
    for j in range(1, k + 1):
        s = _stirling2(k, j)
        if not s:
            continue
        pre = number(1)
        for x in ua:
            pre = pre * poch(x, j)
        if not T.reg:
            for y in lb:
                pre = pre / poch(y, j)
        out = out + s * pre * T.z ** j * fn([x + j for x in ua], [y + j for y in lb], T.z)
    return out


def _anchor_ok(T: _Target, ua, lb) -> str:
    for y in lb:
        m = _int(y)
        if m is not None and m <= 0 and not T.reg:
            return f"the anchor's lower parameter {api.to_text(y)} is a pole"
    tmp = _Target(T.head, T.spec, T.kind, T.p, T.q, T.reg, list(ua), list(lb), T.z, T.zq, T.zc, None)
    ok, why = _arb_ok(tmp)
    return "" if ok else why


def _single_direction(vec):
    nz = [k for k in vec if k]
    if not nz:
        return None, 0
    g = 0
    for k in nz:
        g = math.gcd(g, abs(k))
    return tuple(k // g for k in vec), g        # several parameters may move together along one direction


def _reduction_condition(T: _Target, red, ua, lb) -> tuple:
    """(digits lost, |target| estimate) of sum r_k theta^k F(anchor) at low precision."""
    vals = []
    for k in range(len(red.coefficients)):
        e = _theta_values_expr(T, ua, lb, k)
        vals.append(complex(api.evaluate(e, backend="arb", digits=18)))
    cs = [_cx(c) for c in red.coefficients]
    terms = [c * v for c, v in zip(cs, vals)]
    tot = abs(sum(terms))
    big = sum(abs(t) for t in terms)
    if tot == 0 or not math.isfinite(big):
        return 30.0, tot
    return max(0.0, math.log10(big / tot)), tot


def _cand_shifts_u(T: _Target, ctx, budget) -> Candidate:
    """Parameter shifts of Kummer U through the gauged family (declare.Family.kummer_u): anchors U(a', b', z) and
    theta U = -a' z U(a' + 1, b' + 1, z) by Arb, exact coefficients from the U contiguity relations (DLMF 13.3)."""
    from .declare import Family
    from .shifts import hyper_shift_reduce
    if T.zq is None or ctx.path is not None:
        return Candidate("parameter_shifts", "not_applicable", "principal sheet, exact argument only")
    d = ctx.digits
    favoured = ctx.method == "parameter_shifts" or ctx.goal == "symbolic_relation" or \
        isinstance(ctx.anchor, (tuple, list, dict)) or ctx.anchor == "euler_integral"
    c0 = Candidate("parameter_shifts", cost=2 * _arb_cost(T, d) + 900, trust="numerically_enclosed", lower_bound=True)
    if not favoured and _score(c0, ctx) >= budget:
        c0.status, c0.reason = "pruned", "two anchor values plus the reduction cost more than Arb at the target"
        return c0
    a, b = T.a[0], T.b[0]
    an = ctx.anchor
    if isinstance(an, dict):
        sh = {str(k): int(v) for k, v in an.items()}
        da, db, desc = sh.get("a", 0), sh.get("b", 0), "the given anchor shift"
    elif isinstance(an, (tuple, list)):
        da, db, desc = int(an[0]), int(an[1]), "the given anchor shift (da, db)"
    else:
        ar = _cx(a).real
        da = 0 if ar > 0 else int(math.floor(-ar)) + 1
        db, desc = 0, "Euler-type strip Re(a) > 0 at the anchor (U = 1/Gamma(a) int_0^oo e^(-zt) t^(a-1) " \
                      "(1+t)^(b-a-1) dt, Re z > 0)"
    a2, b2 = a + da, b + db
    names = {"a": _cx(a2), "b": _cx(b2)}
    base = dict(anchor_expr=api.hypergeometricU(a2, b2, T.z), anchor_shift=(da, db), anchor_names=names,
                anchor_desc=desc)
    if da == 0 and db == 0:
        cost = _arb_cost(T, d)
        return Candidate("parameter_shifts", cost=cost, trust="numerically_enclosed",
                         nodes=[PlanNode("anchor", f"the target is its own anchor ({desc}); no shift needed")],
                         params=dict(base, mode="none", direction=None), reason="the target lies in the anchor region")
    G = Family.kummer_u(a2, b2, T.z)
    try:
        red = hyper_shift_reduce(G, Family.kummer_shift(-da, -db), goal="divisors", certify=False)
    except (SingularShiftOperator, UnsupportedDomainError, ZeroDivisionError) as exc:
        return Candidate("parameter_shifts", "not_applicable", f"anchor (da, db) = ({da}, {db}): {exc}")
    ths = [api.hypergeometricU(a2, b2, T.z), -a2 * T.z * api.hypergeometricU(a2 + 1, b2 + 1, T.z)]
    vals = [complex(api.evaluate(e, backend="arb", digits=18)) for e in ths]
    terms = [_cx(cf) * v for cf, v in zip(red.coefficients, vals)]
    tot, big = abs(sum(terms)), sum(abs(t) for t in terms)
    loss = max(0.0, math.log10(big / tot)) if tot > 0 else 30.0
    steps = len(red.path)
    cost = 2 * _arb_cost(T, d + 10) + 200 * steps + 40      # ~200 us per gauged U step (measured 2026-10-26)
    nodes = [PlanNode("anchor", f"U({api.to_text(a2)}, {api.to_text(b2)}, z) and theta U = -a z U(a+1, b+1, z) by Arb; "
                                f"{desc}", identity="DLMF 13.4.4 (integral) / 13.3.22 (derivative)",
                      cost=4 * _arb_cost(T, d)),
             PlanNode("shift", f"U(target) = r0 U(anchor) + r1 theta U(anchor): {steps} lattice steps, exact rational "
                               "r_k at this z", identity="U contiguity relations (DLMF 13.3.7-13.3.10, 13.3.22) as "
                               "gauge-conjugated steps of the Kummer-U family", cost=200 * steps),
             PlanNode("combine", f"exact coefficients x anchor balls; predicted cancellation {loss:.1f} digits",
                      condition=loss)]
    params = dict(base, mode="reduction_u", direction="forward", avoids_poles=True, no_singular_step=True,
                  _G=G, _shift=Family.kummer_shift(-da, -db), _thetas=ths, steps=steps)
    return Candidate("parameter_shifts", cost=cost, condition=loss, trust="numerically_enclosed", nodes=nodes,
                     params=params, reason=f"exact Kummer-U contiguity reduction ({steps} steps)")


def _cand_shifts(T: _Target, ctx, budget) -> Candidate:
    if T.kind != "pfq":
        return _cand_shifts_u(T, ctx, budget)
    if T.zq is None:
        return Candidate("parameter_shifts", "not_applicable", "needs an exact (Gaussian) rational argument")
    if ctx.path is not None:
        return Candidate("parameter_shifts", "not_applicable", "principal sheet only (a path: transport)")
    if T.term is not None and ctx.method != "parameter_shifts":
        return Candidate("parameter_shifts", "not_applicable", "terminating series (arb_direct sums it exactly)")
    d = ctx.digits
    arb_ok, _ = _arb_ok(T)
    if not arb_ok and T.term is None:
        return Candidate("parameter_shifts", "not_applicable", "every anchor has the same argument z, where Arb has "
                                                               "no certified method either (shifts do not move z)")
    favoured = ctx.method == "parameter_shifts" or ctx.goal == "symbolic_relation" or \
        isinstance(ctx.anchor, (RecurrenceCase, tuple, list, dict)) or ctx.anchor == "euler_integral"
    lb = 2 * _arb_cost(T, d) + 900
    c0 = Candidate("parameter_shifts", cost=lb, trust="numerically_enclosed", lower_bound=True)
    if not favoured and _score(c0, ctx) >= budget:
        c0.status, c0.reason = "pruned", ("two anchor values plus the reduction cost more than the best route; the "
                                          "target needs no shift for Arb" if arb_ok else
                                          "costlier than the best route")
        return c0
    opts = _shift_options(T, ctx)
    if not opts:
        return Candidate("parameter_shifts", "not_applicable", "no Euler-integral anchor (needs q >= 1)")
    best, notes = None, []
    # branch and bound over the anchors: the shortest shifts first; an anchor whose cheap lower bound (the anchor
    # values plus the steps at their minimal cost) cannot beat the best one is not built (building a 1000-step
    # reduction or a recurrence analysis costs far more than evaluating the chosen route)
    opts = sorted(opts, key=lambda o: sum(abs(k) for k in o[0]))
    pruned = 0
    for vec, desc, pair in opts:
        ua = [x + k for x, k in zip(T.a, vec[:T.p])]
        lb_ = [y + k for y, k in zip(T.b, vec[T.p:])]
        why = _anchor_ok(T, ua, lb_)
        if why:
            notes.append(f"anchor {vec}: {why}")
            continue
        if best is not None:
            n_steps = sum(abs(k) for k in vec)
            dv, nn = _single_direction(tuple(-k for k in vec))
            per = 45 if (nn >= 12 and dv is not None and T.rank == 2) else 100
            if 2 * _arb_cost(T, d + 10) * T.rank / 2 + per * n_steps >= best[0]:
                pruned += 1
                continue
        try:
            c = _shift_candidate(T, ctx, vec, desc, pair, ua, lb_)
        except (SingularShiftOperator, NoStableRecurrence, InsufficientBoundaryData, ZeroDivisionError,
                UnsupportedDomainError) as exc:
            notes.append(f"anchor {vec}: {exc}")
            continue
        key = c.cost * (1 + c.condition / max(d, 1))
        if best is None or key < best[0]:
            best = (key, c)
    if best is None:
        return Candidate("parameter_shifts", "not_applicable", "; ".join(notes) or "no admissible anchor")
    c = best[1]
    if len(opts) > 1:
        c.reason += f" (best of {len(opts)} anchors by steps and predicted cancellation" + \
            (f"; {pruned} pruned by their lower bound)" if pruned else ")")
    return c


def _shift_candidate(T: _Target, ctx, vec, desc, pair, ua, lb) -> Candidate:
    from .shifts import hyper_shift_reduce
    d = ctx.digits
    shift = tuple(-k for k in vec)                      # anchor -> target
    names = _anchor_names(T, ua, lb, pair)
    fn = api.hypergeometricPFQRegularized if T.reg else api.hypergeometricPFQ
    anchor_expr = fn(list(ua), list(lb), T.z)
    base = dict(anchor_expr=anchor_expr, anchor_shift=tuple(vec), anchor_names=names, anchor_desc=desc,
                _ua=list(ua), _lb=list(lb), shift=shift)
    if not any(shift):
        cost = _arb_cost(T, d)
        node = PlanNode("anchor", f"the target is its own anchor ({desc}); no shift needed", cost=cost)
        return Candidate("parameter_shifts", cost=cost, trust="numerically_enclosed", nodes=[node],
                         params=dict(base, mode="none", direction=None),
                         reason="the target lies in the anchor region")
    dvec, N = _single_direction(shift)
    anc_cost = 2 * _arb_cost(T, d + 10) * T.rank / 2
    if N >= 12 and dvec is not None and T.rank == 2:
        return _recurrence_candidate(T, ctx, base, dvec, N, anc_cost)
    G = _family(T, ua, lb)
    red = hyper_shift_reduce(G, shift, goal="divisors", certify=False)
    loss, _ = _reduction_condition(T, red, ua, lb)
    steps = len(red.path)
    cost = anc_cost + 100 * steps + 0.02 * steps ** 2 * d + 40      # ~100 us per exact step (measured)
    divs = sorted({api.to_text(x.expr) for st in red.path for x in st.divisors if not _num_only(x.expr)})
    path_text = ", ".join(f"{s.kind}[{s.index}]" for s in red.path)
    nodes = [PlanNode("anchor", f"{api.to_text(anchor_expr)} and theta^k of it (k < {T.rank}) by Arb: certified "
                                f"balls; {desc}",
                      identity="Euler integral Gamma(c)/(Gamma(b)Gamma(c-b)) int t^(b-1)(1-t)^(c-b-1)(1-zt)^(-a) dt "
                               "converges here (independent check: crosscheck=True)" if "Euler" in desc else
                      "the anchor is evaluated directly",
                      assumptions=tuple(f"{k} = {v.real:.4g}" + (f"{v.imag:+.4g}i" if v.imag else "")
                                        for k, v in names.items()), cost=anc_cost),
             PlanNode("shift", f"F(target) = sum_k r_k theta^k F(anchor): lattice path of {steps} steps ({path_text}), "
                               "exact rational r_k at this z",
                      identity="contiguity relations (theta + a_i) F = a_i F(a_i + 1), (theta + b_j - 1) F = (b_j - 1) "
                               "F(b_j - 1) and their inverses modulo the annihilator (DLMF 15.5, 16.3); "
                               "certificate: shifts.hyper_shift_reduce(..., certify=True)",
                      assumptions=(("steps avoid the divisors " + ", ".join(divs)) if divs else
                                   "no step on a singular divisor",), cost=350 * steps),
             PlanNode("combine", f"exact coefficients x anchor balls (interval arithmetic); predicted cancellation "
                                 f"{loss:.1f} digits, anchors computed with {d + int(loss) + 10} digits",
                      cost=40, condition=loss)]
    params = dict(base, mode="reduction", direction="forward", avoids_poles=True, no_singular_step=True,
                  steps=steps, path=path_text)
    return Candidate("parameter_shifts", cost=cost, condition=loss, trust="numerically_enclosed", nodes=nodes,
                     params=params, reason=f"exact contiguity reduction from the anchor ({steps} steps)")


def _num_only(e) -> bool:
    return not api.free_symbols(api._as_expr(e))


def _rec_data(T: _Target, ua, lb, dvec):
    """The three-term recurrence of y(n) = F(anchor + n d) at this z, and its coefficient polynomials (exact)."""
    from .declare import Family
    from .shifts import hyper_shift_recurrence
    zs = api.symbol("hgzrec")
    G = Family.pfq(list(ua), list(lb), zs, regularized=T.reg)
    rec = hyper_shift_recurrence(G, dvec).substitute({zs: T.z})
    return rec


def _mp_anchor(T, ua, lb, k, digits):
    import mpmath as mp
    fn = api.hypergeometricPFQRegularized if T.reg else api.hypergeometricPFQ
    b = api.evaluate(fn([x for x in ua], [y for y in lb], T.z), backend="arb", digits=digits)
    with mp.workdps(digits + 5):
        return mp.mpc(mp.mpf(b.real), mp.mpf(b.imag)) if b.imag not in ("0", "") else mp.mpf(b.real)


def _recurrence_candidate(T: _Target, ctx, base, dvec, N, anc_cost) -> Candidate:
    from .shifts import propagate_recurrence
    import mpmath as mp
    d = ctx.digits
    ua, lb = base["_ua"], base["_lb"]
    rec = _rec_data(T, ua, lb, dvec)
    ua1 = [x + k for x, k in zip(ua, dvec[:T.p])]
    lb1 = [y + k for y, k in zip(lb, dvec[T.p:])]
    pd = 40
    with mp.workdps(pd + 10):
        y0 = _mp_anchor(T, ua, lb, 0, pd + 10)
        y1 = _mp_anchor(T, ua1, lb1, 0, pd + 10)
        pr = propagate_recurrence(rec, {0: y0, 1: y1}, N, digits=pd)
    method = pr.method
    loss = math.log10(max(pr.condition, 1.0)) if math.isfinite(pr.condition) else 1e4
    direction = {"forward": "forward", "olver": "olver", "backward_miller": "backward_miller"}.get(method, method)
    an = pr.analysis
    roots = ", ".join(f"{complex(t):.4g} n^{float(k):g}" for t, k, _ in an.roots) if an is not None else "?"
    minimal = method == "olver"
    if minimal and loss > 3000:
        direction = "fallback"
    P = d + 10 + (int(loss) + 5 if minimal else int(loss) + 2)
    # execution: the mpmath propagation (forward ~ 25 us/step; Olver + Miller ~ 2.5x) and the interval product at P
    # digits (~ 20 us + 0.05 P us per step); the same mpmath propagation also runs once while planning (in
    # plan.planning_cost). Measured 2026-10-26 (h_cost): forward N = 30 .. 1000 at 30 / 60 digits, minimal N = 30 ..
    # 1000 (P up to ~1000 digits).
    per_step = 45 + 0.05 * P + (35 + 0.02 * P if minimal else 0)
    cost = anc_cost * (1 + P / max(d, 1)) / 2 + N * per_step
    if direction == "fallback":          # the loss exceeds 3000 digits: execution is Arb at the target
        cost = _arb_cost(T, d)
    nodes = [PlanNode("anchor", f"y(0) = {api.to_text(base['anchor_expr'])}, y(1) = the next lattice point, by Arb "
                                f"(certified balls, {P} digits); {base['anchor_desc']}", cost=anc_cost),
             PlanNode("analysis", f"y(n) = F(anchor + n {dvec}) solves A y(n+1) + B y(n) + C y(n-1) = 0; "
                                  f"Poincare-Perron roots {roots}" + (f" ({an.note})" if an is not None else "") +
                                  ("; the wanted solution is MINIMAL (recessive): forward recurrence amplifies errors "
                                   f"by ~10^{loss:.0f}" if minimal else f"; forward condition ~10^{loss:.1f}"),
                      identity="shifts.hyper_shift_recurrence (DLMF 15.5.11-type three-term relation), "
                               "shifts.analyse_recurrence"),
             PlanNode("propagate", ("Olver's algorithm (backward, automatic end index), checked by Miller's backward "
                                    "recurrence" if minimal else "forward recurrence") + f" over {N} steps (mpmath)",
                      identity="Olver (1967), Gautschi (1967)" if minimal else "stable forward recurrence",
                      cost=N * (25 + (35 + 0.02 * P if minimal else 0))),
             PlanNode("certify", f"interval transfer-matrix product (exact coefficient matrices x Arb balls, outward "
                                 f"dyadic rounding) at {P} digits: a rigorous enclosure; the "
                                 f"{'Olver' if minimal else 'forward'} value must lie inside it",
                      identity="interval arithmetic on y(n+1) = -(B/A) y(n) - (C/A) y(n-1)", cost=N * (20 + 0.05 * P),
                      condition=loss)]
    params = dict(base, mode="recurrence", direction=direction, dvec=dvec, N=N, work_digits=P,
                  avoids_poles=True, no_singular_step=True, _rec=rec, propagation=method,
                  forward_condition=pr.condition)
    why = (f"three-term recurrence over {N} steps; " + ("minimal solution -> Olver/Miller value, certified by a "
                                                        "raised-precision interval product" if minimal else
                                                        "dominant/neutral solution -> forward"))
    return Candidate("parameter_shifts", cost=cost, condition=0.0 if minimal else loss, trust="numerically_enclosed",
                     nodes=nodes, params=params, reason=why)


# ============================================================================================== planning


_PLAN_CACHE: "OrderedDict" = OrderedDict()
_CACHE_STATS = {"hits": 0, "misses": 0}


def clear_plan_cache():
    _PLAN_CACHE.clear()
    _ASYM_CACHE.clear()
    _CACHE_STATS.update(hits=0, misses=0)


def plan_cache_info() -> dict:
    return dict(_CACHE_STATS, size=len(_PLAN_CACHE))


_BUILDERS = {"unit_argument": lambda T, ctx, budget: _cand_unit(T, ctx, budget),
             "divergent_summation": lambda T, ctx, budget: _cand_divergent(T, ctx, budget),
             "arb_direct": _cand_arb, "special_case": _cand_special, "transformation": _cand_transformation,
             "connection_value": _cand_connection, "resonant_limit": _cand_resonant, "asymptotic": _cand_asymptotic,
             "transport": _cand_transport, "parameter_shifts": _cand_shifts, "mpmath": _cand_mpmath}


def _near_singular(T: _Target, path) -> list:
    out = []
    eps = 1e-3
    if T.kind == "pfq" and T.p == T.q + 1 and 0 < abs(1 - T.zc) < eps:
        out.append("W_NEAR_SINGULAR")
    if T.kind == "u" and 0 < abs(T.zc) < eps:
        out.append("W_NEAR_SINGULAR")
    if path is not None:
        sing = _singular_points(T)
        pts = [complex(p) for p in path.points]
        for p0, p1 in zip(pts, pts[1:]):
            for s in sing:
                dd = p1 - p0
                t = 0.0 if dd == 0 else max(0.0, min(1.0, ((s - p0) * dd.conjugate()).real / abs(dd) ** 2))
                if 0 < abs(p0 + t * dd - s) < eps:
                    out.append("W_NEAR_SINGULAR")
    res = _resonance(T)
    if T.kind == "pfq" and (T.p, T.q) == (2, 1):
        a, b = T.a
        c = T.b[0]
        for name, dd in (("c-a-b", c - a - b), ("a-b", a - b)):
            if res.get(name) is None:
                v = _cx(api.expand(dd))
                if abs(v.imag) < 1e-12 and 0 < abs(v.real - round(v.real)) < 1e-6:
                    out.append("W_NEAR_SINGULAR")
    return sorted(set(out))


def _plan_target(T: _Target, ctx) -> Plan:
    _pole_check(T)
    warnings = _near_singular(T, ctx.path)
    sig = _signature(T, ctx)
    order = list(_UNIVARIATE)
    if ctx.method != "auto":
        if ctx.method not in order:
            raise UnsupportedDomainError(f"method {ctx.method!r} does not apply to {T.name()} (edges: "
                                         f"{', '.join(_UNIVARIATE)})")
        order = [ctx.method] + [m for m in order if m != ctx.method]
    # cached plan: build only the cached method with its hint
    if ctx.hint is None and getattr(ctx, "_use_cache", False) and sig in _PLAN_CACHE:
        meth, hint = _PLAN_CACHE[sig]
        ctx.hint = hint
        c = _BUILDERS[meth](T, ctx, math.inf)
        if c.ok and (not ctx.certified or c.trust in ENCLOSED):
            c.status = "chosen"
            c.score = _score(c, ctx)
            _CACHE_STATS["hits"] += 1
            _PLAN_CACHE.move_to_end(sig)
            return Plan(T.head, T.spec, ctx.digits, ctx.goal, ctx.method, ctx.allow, ctx.certified, ctx.path,
                        ctx.anchor, [c], c, warnings, cached=True, signature=sig)
        ctx.hint = None
    _CACHE_STATS["misses"] += 1
    cands = []
    best = None
    budget = math.inf
    for m in order:
        allowed = ctx.allowed(m)
        if not allowed:
            # excluded methods: report applicability and a cheap cost only
            c = _cheap_view(T, ctx, m)
            if c.status not in ("not_applicable",):
                c.status = "rejected"
                c.reason = ctx.excluded_reason(m) + (f" ({c.reason})" if c.reason else "")
            cands.append(c)
            continue
        c = _BUILDERS[m](T, ctx, budget)
        if c.ok:
            if ctx.certified and c.trust not in ENCLOSED:
                c.status = "rejected"
                c.reason = f"delivers {c.trust}, not an enclosure (certified=True)"
            else:
                c.score = _score(c, ctx)
                if c.score < budget:
                    budget = c.score
                    best = c
        cands.append(c)
    for c in cands:
        if c is best:
            c.status = "chosen"
        elif c.status == "applicable":
            c.reason = (c.reason + "; " if c.reason else "") + \
                (f"score {c.score:.3g} vs {best.score:.3g}" if best is not None else "")
            if best is not None and _goal_factor(ctx, c.method, c) > 1 and _goal_factor(ctx, best.method, best) == 1:
                c.reason = f"does not serve goal={ctx.goal!r}; " + c.reason
            elif best is not None:
                c.reason = f"costlier than {best.method}: " + c.reason
    plan = Plan(T.head, T.spec, ctx.digits, ctx.goal, ctx.method, ctx.allow, ctx.certified, ctx.path, ctx.anchor,
                cands, best, warnings, signature=sig)
    if best is not None and getattr(ctx, "_use_cache", False):
        hint = {"edge": best.params.get("edge")} if best.method == "transformation" else {}
        _PLAN_CACHE[sig] = (best.method, hint)
        if len(_PLAN_CACHE) > 512:
            _PLAN_CACHE.popitem(last=False)
    return plan


def _cheap_view(T: _Target, ctx, m: str) -> Candidate:
    """Applicability and a lower-bound cost of an excluded method (no expensive refinement)."""
    try:
        if m == "arb_direct":
            return _cand_arb(T, ctx, math.inf)
        if m == "transport":
            return _cand_transport(T, ctx, math.inf)
        if m == "mpmath":
            c = _cand_mpmath(T, ctx, math.inf)
            return c
        if m == "connection_value":
            return _cand_connection(T, ctx, math.inf)
        if m == "resonant_limit":
            return _cand_resonant(T, ctx, math.inf)
        if m == "asymptotic":
            return _cand_asymptotic(T, ctx, math.inf)
        if m == "unit_argument":
            return _cand_unit(T, ctx, math.inf)
        if m == "divergent_summation":
            return _cand_divergent(T, ctx, math.inf)
    except Exception as exc:  # noqa: BLE001
        return Candidate(m, "not_applicable", str(exc))
    return Candidate(m, "applicable", "", lower_bound=True)


def hyper_plan(F, z=None, *, digits: int = 30, method: str = "auto", goal: str = "certified", allow=None,
               certified: bool = True, path=None, anchor="auto", substitutions=None, cache: bool = False,
               summation: str | None = None, direction=None, convention: str = "principal") -> Plan:
    """The evaluation plan of one hypergeometric head with numerical parameters (HGE §10).

    ``method``: "auto" or one of METHODS (aliases: "flint"/"arb" -> arb_direct, "ode" -> transport, "contiguous"
    -> parameter_shifts, ...); ``goal``: "certified", "fast_float", "continuation", "symbolic_relation";
    ``allow``: restrict to these methods; ``certified=False`` admits heuristic routes (mpmath, uncertified
    asymptotics); ``path``: a ContinuationPath (or list of exact points) ending at z - the value on that sheet
    (transport); ``anchor`` for parameter shifts: "auto", "euler_integral", "convergent", an explicit shift
    vector/dict, or a RecurrenceCase (``F`` may also be one); ``cache=True`` reuses the method of a cached plan with
    the same signature; ``convention`` ("principal" or "mathematica", Appell heads only: see appell.plan_appell).
    Raises ParameterPole at a genuine pole; a plan without a route has status
    "no_certified_method" (Plan.execute raises NoCertifiedMethod). ``plan.estimated_cost`` predicts the execution
    (microseconds); ``plan.planning_us`` is the measured time spent planning (anchor search, recurrence analysis)."""
    import time as _time
    t0 = _time.perf_counter()
    plan = _hyper_plan(F, z, digits=digits, method=method, goal=goal, allow=allow, certified=certified, path=path,
                       anchor=anchor, substitutions=substitutions, cache=cache, summation=summation,
                       direction=direction, convention=convention)
    try:
        plan.planning_us = 1e6 * (_time.perf_counter() - t0)
    except AttributeError:
        pass
    return plan


def _hyper_plan(F, z=None, *, digits, method, goal, allow, certified, path, anchor, substitutions, cache, summation,
                direction, convention) -> Plan:
    goal = str(goal)
    if goal not in GOALS:
        raise ValueError(f"goal must be one of {GOALS}")
    m = _canon(method)
    if allow is not None:
        allow = tuple(_canon(x) for x in allow)
    if isinstance(F, RecurrenceCase):
        if anchor == "auto":
            anchor = F
        F = F.target
    e = api._as_expr(F) if not isinstance(F, tuple) else hyper_spec(F).head(F[2])
    if substitutions:
        e = api.substitute(e, substitutions)
    from .appell import is_appell, plan_appell
    if is_appell(e):          # Appell F1..F4: their own representation graph (appell.py)
        if z is not None:
            raise UnsupportedDomainError("z= is for univariate heads; substitute x and y")
        return plan_appell(e, digits=int(digits), method=m or "auto", goal=goal, allow=allow, certified=certified,
                           path=path, convention=convention)
    if convention != "principal":
        raise ValueError("convention= applies to Appell heads (appell.CONVENTIONS); univariate heads follow "
                         "Mathematica's principal values")
    if derivative_target(e) is not None:       # parameter derivatives (HG4)
        if z is not None:
            e = api.rebuild(e, list(e.args[:-1]) + [api._as_expr(z)])
        ctx = _Ctx(int(digits), goal, m, allow, bool(certified), path, anchor)
        return _plan_derivative(e, ctx)
    if z is not None:
        e = api.rebuild(e, list(e.args[:-1]) + [api._as_expr(z)]) if e.kind == "call" else e
    if path is not None and not isinstance(path, ContinuationPath):
        path = ContinuationPath(path)
    if goal == "fast_float":
        digits = min(int(digits), 17)
    T = _analyse(e)
    if path is not None and T.zq is not None and path.end != T.zq:
        raise UnsupportedDomainError(f"the path ends at {path.end}, the argument is {T.zq}")
    ctx = _Ctx(int(digits), goal, m, allow, bool(certified), path, anchor, summation=summation, direction=direction)
    ctx._use_cache = bool(cache)
    return _plan_target(T, ctx)


# ============================================================================================== execution


@dataclass
class _Out:
    ball: CBall | None
    steps: list
    warnings: list = field(default_factory=list)
    sheet: str = "principal"
    path: object = None
    relation: object = None
    crosscheck: dict = field(default_factory=dict)
    trust: str = "numerically_enclosed"
    mp_value: object = None


def _execute(plan: Plan, digits: int, crosscheck: bool = False):
    from .numeric import HyperResult
    if plan.chosen is None:
        reasons = "; ".join(f"{c.method}: {c.reason}" for c in plan.candidates if c.reason)
        raise NoCertifiedMethod(f"no route for {api.to_text(plan.target)} delivers the requested evidence: {reasons}",
                                data={"target": api.to_text(plan.target)},
                                hint="certified=False admits heuristic values; see hyper_plan(...).explain()")
    runner = getattr(plan, "runner", None)       # Appell heads and parameter derivatives: their own graphs
    T = _analyse(plan.target) if runner is None else None
    c = plan.chosen
    others = sorted([x for x in plan.candidates if x.status == "applicable" and x is not c], key=lambda x: x.score)
    failures = []
    for cand in [c] + others:
        try:
            out = (runner(plan, cand, digits, crosscheck) if runner is not None else
                   _RUNNERS[cand.method](T, cand, digits, plan, crosscheck))
            break
        except ParameterPole:
            raise
        except (NumericalPrecisionError, UnsupportedDomainError, SingularShiftOperator, NoStableRecurrence,
                InsufficientBoundaryData, ZeroDivisionError) as exc:
            failures.append(f"{cand.method}: {type(exc).__name__}: {exc}")
    else:
        raise NoCertifiedMethod(f"every applicable route for {api.to_text(plan.target)} failed at run time: "
                                + "; ".join(failures), data={"failures": failures},
                                hint="see hyper_plan(...).explain(); certified=False admits heuristic values")
    if failures:
        plan.failures = failures
        plan.executed = cand
    c = cand
    warnings = sorted(set(plan.warnings + out.warnings))
    if out.ball is None:
        # heuristic value
        v = out.mp_value
        import mpmath as mp
        with mp.workdps(digits + 5):
            vc = mp.mpc(v)
            ball = api.Ball(mp.nstr(vc.real, digits), mp.nstr(vc.imag, digits), math.nan, float(vc.real),
                            float(vc.imag), False)
        if "W_HEURISTIC" not in warnings:
            warnings.append("W_HEURISTIC")
        return HyperResult(value=ball, trust="heuristic", plan=plan, digits=digits, sheet=out.sheet, path=out.path,
                           warnings=warnings, enclosure=None, relation=out.relation, method=c.method,
                           crosscheck=out.crosscheck)
    acc = _acc(out.ball)
    if acc < digits - 0.5 and not out.ball.contains_zero():
        warnings.append("W_NEAR_SINGULAR")
    elif out.ball.contains_zero() and max(out.ball.re_rad, out.ball.im_rad) > 0:
        # an enclosure of a value too small to resolve: 0 +- radius is correct but carries no relative digits
        warnings.append("W_PRECISION")
    return HyperResult(value=cball_to_ball(out.ball, digits), trust=out.trust, plan=plan, digits=digits,
                       sheet=out.sheet,
                       path=out.path, warnings=sorted(set(warnings)), enclosure=out.ball, relation=out.relation,
                       method=c.method, crosscheck=out.crosscheck)


def _escalate(fn, digits: int, tries: int = 4):
    """Run fn(working_digits) -> CBall until it is accurate to ``digits`` (precision raised by the shortfall)."""
    work = digits + 5
    last = None
    for _ in range(tries):
        b = fn(work)
        last = b
        acc = _acc(b)
        if acc >= digits or b.contains_zero() and max(b.re_rad, b.im_rad) < Fraction(1, 10 ** digits):
            return b, work
        short = digits - acc if math.isfinite(acc) else digits
        work = int(work + short + 10)
    return last, work


def _run_arb(T, c, digits, plan, crosscheck) -> _Out:
    b, work = _escalate(lambda dd: ball_to_cball(api.evaluate(T.head, backend="arb", digits=dd)), digits, tries=2)
    return _Out(b, [n.text for n in c.nodes])


def _run_special(T, c, digits, plan, crosscheck) -> _Out:
    closed = c.params["closed"]
    b, _ = _escalate(lambda dd: _ball(closed, dd), digits, tries=3)
    out = _Out(b, [n.text for n in c.nodes], relation=api.equal(T.head, closed) if hasattr(api, "equal") else closed)
    out.relation = closed
    return out


def _run_transformation(T, c, digits, plan, crosscheck) -> _Out:
    from .transform import hyper_2f1_transform_eval
    a, b = T.a
    cc = T.b[0]
    edge = c.params["edge"]

    def f(dd):
        v, _ = hyper_2f1_transform_eval(a, b, cc, T.zq, dd, method=edge)
        if T.reg:
            v = v * _ball(1 / api.gamma(cc), dd + 5)
        return v
    ball, _ = _escalate(f, digits)
    rel = None
    if plan.goal == "symbolic_relation":
        from .transform import hyper_transform
        try:
            rel = hyper_transform(api.hypergeometric2F1(a, b, cc, T.z), to=edge) if edge not in ("identity",) else None
        except Exception:  # noqa: BLE001
            rel = None
    return _Out(ball, [n.text for n in c.nodes], relation=rel)


def _run_transport(T, c, digits, plan, crosscheck) -> _Out:
    from .germ import hyper_continue, hyper_germ
    path = c.params.get("path")
    holder = {}

    def f(dd):
        g = hyper_continue(T.spec, path, digits=dd) if path is not None else hyper_germ(T.spec, at=T.zq, digits=dd)
        holder["g"] = g
        return g.value
    ball, _ = _escalate(f, digits, tries=3)
    g = holder["g"]
    out = _Out(ball, [n.text for n in c.nodes] + list(g.info.get("steps", [])))
    out.sheet = "principal" if (path is None and g.sheet.principal) else g.sheet.describe()
    out.path = g.path
    out.relation = g
    return out


def _expansion_ball(T: _Target, limit, terms: int, digits: int, direction: float = 0.0) -> CBall:
    """A certified ball of a convergent (or Olver-bounded) expansion: exact pieces by Arb, certified constants as
    balls, plus the remainder bound."""
    dig = int(-(-(digits + 10) // 10) * 10)
    A, var = _asym_cached(T.spec, limit, terms, dig, direction)
    rb = A.remainder_bound
    if rb.kind != "certified" or rb.at is None:
        raise NoCertifiedMethod("the expansion has no certified remainder here")
    bound = rb.at(complex(T.zc))
    if bound is None:
        raise NoCertifiedMethod("the remainder bound does not apply at this point")
    formal = A.formal_series
    syms = [api.symbol(k) for k, v in A.connection_constants.items() if v.get("exact") is None]
    zero = {s: 0 for s in syms}
    sub = {var: T.z}
    base = api.substitute(api.substitute(formal, zero), sub)
    total = _ball(base, digits + 15) if not _is_zero_expr(base) else CBall(0)
    for name, v in A.connection_constants.items():
        if v.get("exact") is not None:
            continue
        s = api.symbol(name)
        piece = api.substitute(api.substitute(formal, {**zero, s: 1}), sub)
        piece = api.expand(piece - base) if not _is_zero_expr(base) else piece
        pb = _ball(piece, digits + 15)
        total = total + v["ball"] * pb
    r = Fraction(bound * 1.0001 + 1e-300) if math.isfinite(bound) else Fraction(10) ** 300
    return CBall(total.re, total.im, total.re_rad + r, total.im_rad + r)


def _is_zero_expr(e) -> bool:
    return e.kind == "number" and e == 0


def _run_asymptotic(T, c, digits, plan, crosscheck) -> _Out:
    n = c.params["terms"]
    limit = c.params["limit"]
    if c.trust == "heuristic":
        A, var = _asym_cached(T.spec, limit, n, digits + 10, float(cmath.phase(T.zc)))
        v, _ = A.evaluate(T.z, digits)
        return _Out(None, [x.text for x in c.nodes], mp_value=v, trust="heuristic", warnings=["W_HEURISTIC"])
    direction = float(cmath.phase(T.zc)) if T.kind == "u" else 0.0
    holder = {"n": n}

    def f(dd):
        nn = holder["n"]
        if T.kind != "u":
            nn = max(nn, _expansion_terms(T, limit, dd))
            nn = int(-(-nn // 8) * 8)
        else:
            nb = _u_bound_terms(_cx(T.a[0]), _cx(T.b[0]), T.zc, dd)
            if nb is None:
                raise NoCertifiedMethod("Olver's bound cannot reach this accuracy")
            nn = max(1, nb[0])
        holder["n"] = nn
        return _expansion_ball(T, limit, nn, dd, direction)
    ball, _ = _escalate(f, digits, tries=3)
    return _Out(ball, [x.text for x in c.nodes])


def _run_resonant(T, c, digits, plan, crosscheck) -> _Out:
    limit = c.params["limit"]
    holder = {"n": c.params["terms"]}

    def f(dd):
        nn = max(holder["n"], _expansion_terms(T, limit, dd))
        nn = int(-(-nn // 8) * 8)
        holder["n"] = nn
        return _expansion_ball(T, limit, nn, dd)
    ball, _ = _escalate(f, digits, tries=3)
    out = _Out(ball, [x.text for x in c.nodes])
    if plan.goal == "symbolic_relation" or crosscheck:
        from .poles import hyper_parameter_limit
        RL = hyper_parameter_limit(T.head, at=api.oo if limit == "infinity" else 1)
        out.relation = RL
        out.crosscheck["combined_laurent_valid"] = RL.has_valid_combined_laurent_expansion
        if crosscheck:
            v = RL.evaluate(z=T.z, dps=min(digits, 60))
            out.crosscheck["resonant_limit_mpmath_agrees"] = ball.agrees(v, min(digits, 60) - 8)
    return out


def _run_connection(T, c, digits, plan, crosscheck) -> _Out:
    from .continuation import hyper_connection_matrix, hyper_system

    def f(dd):
        cm = hyper_connection_matrix(T.spec, 0, 1, digits=dd + 5)
        sys_ = hyper_system(T.spec)
        j = sys_.analytic_index(sys_.local_basis(0))
        i = sys_.local_basis(1).index(number(0), 0)
        return cm.matrix[i, j]
    ball, _ = _escalate(f, digits, tries=3)
    # the value is real for real parameters: the exact imaginary part is 0 when the ball allows it
    return _Out(ball, [x.text for x in c.nodes])


def _run_mpmath(T, c, digits, plan, crosscheck) -> _Out:
    import mpmath as mp
    with mp.workdps(digits + 15):
        if T.kind == "u":
            from .system import to_mp
            v = mp.hyperu(to_mp(T.a[0]), to_mp(T.b[0]), to_mp(T.z))
        else:
            from .declare import Family
            v = Family.pfq(T.a, T.b, T.z, regularized=T.reg).numeric(dps=digits + 10)
    return _Out(None, [x.text for x in c.nodes], mp_value=v, trust="heuristic", warnings=["W_HEURISTIC"])


def _run_shifts(T, c, digits, plan, crosscheck) -> _Out:
    p = c.params
    mode = p.get("mode")
    ua, lb = p.get("_ua"), p.get("_lb")
    if mode == "none":
        return _run_arb(T, c, digits, plan, crosscheck)
    if mode == "recurrence":
        return _run_recurrence(T, c, digits, plan, crosscheck)
    from .shifts import hyper_shift_reduce
    if mode == "reduction_u":
        red = hyper_shift_reduce(p["_G"], p["_shift"], goal="divisors", certify=plan.goal == "symbolic_relation")
        loss = c.condition

        def fu(dd):
            tot = CBall(0)
            for cf, th in zip(red.coefficients, p["_thetas"]):
                tot = tot + _ball(cf, dd + int(loss) + 10) * _ball(th, dd + int(loss) + 5)
            return tot
        ball, _ = _escalate(fu, digits)
        out = _Out(ball, [x.text for x in c.nodes], relation=red)
        if red.operator_certificate is not None:
            out.crosscheck["operator_certificate"] = bool(red.operator_certificate.proved)
        return out
    certify = plan.goal == "symbolic_relation" or crosscheck
    G = _family(T, ua, lb)
    red = hyper_shift_reduce(G, p["shift"], goal="divisors", certify=certify)
    coeffs = [_exact(x) if qqi(x) is not None else None for x in red.coefficients]
    loss = c.condition

    def f(dd):
        tot = CBall(0)
        for k, r in enumerate(red.coefficients):
            th = _ball(_theta_values_expr(T, ua, lb, k), dd + int(loss) + 5)
            rk = coeffs[k] if coeffs[k] is not None else _ball(r, dd + int(loss) + 10)
            tot = tot + rk * th
        return tot
    ball, work = _escalate(f, digits)
    out = _Out(ball, [x.text for x in c.nodes])
    out.relation = red
    if certify and red.certificate is not None:
        out.crosscheck["certificate"] = bool(red.certificate.proved)
    if crosscheck and (T.p, T.q) == (2, 1) and _check_condition("Re(c) > Re(b) > 0", p["anchor_names"]) and \
            not (T.zc.imag == 0 and T.zc.real >= 1):
        out.crosscheck["euler_quadrature_agrees"] = _euler_check(T, ua, lb, p)
    return out


def _euler_check(T, ua, lb, p) -> bool:
    """Independent check of the anchor: Euler's integral by mpmath quadrature (30 digits)."""
    import mpmath as mp
    from .system import to_mp
    with mp.workdps(40):
        u0, u1 = (to_mp(x) for x in ua)
        c_ = to_mp(lb[0])
        a_, b_ = (u0, u1) if (c_ - u1).real > 0 and u1.real > 0 else (u1, u0)   # Euler order: integrate over b
        x = to_mp(T.z)
        f = lambda t: t ** (b_ - 1) * (1 - t) ** (c_ - b_ - 1) * (1 - x * t) ** (-a_)  # noqa: E731
        v = mp.gamma(c_) / (mp.gamma(b_) * mp.gamma(c_ - b_)) * mp.quad(f, [0, mp.mpf(1) / 2, 1])
        ref = _ball(api.hypergeometricPFQ(list(ua), list(lb), T.z), 30)
        return ref.agrees(v, 20)


def _run_recurrence(T, c, digits, plan, crosscheck) -> _Out:
    from .shifts import propagate_recurrence
    import mpmath as mp
    p = c.params
    ua, lb, dvec, N = p["_ua"], p["_lb"], p["dvec"], p["N"]
    rec = p["_rec"]
    ua1 = [x + k for x, k in zip(ua, dvec[:T.p])]
    lb1 = [y + k for y, k in zip(lb, dvec[T.p:])]
    polys = _rec_polys(rec)
    loss0 = math.log10(max(p.get("forward_condition", 1.0), 1.0))
    minimal = p.get("propagation") == "olver"
    fn = api.hypergeometricPFQRegularized if T.reg else api.hypergeometricPFQ
    e0, e1 = fn(list(ua), list(lb), T.z), fn(list(ua1), list(lb1), T.z)
    out = _Out(None, [x.text for x in c.nodes])
    if p.get("direction") == "fallback":
        b, _ = _escalate(lambda dd: _ball(T.head, dd), digits)
        out.ball = b
        out.steps.append("fallback: the loss exceeds 3000 digits; Arb at the target")
        return out
    # the mpmath value (direction from the stability analysis)
    with mp.workdps(digits + 25):
        y0 = _mp_anchor(T, ua, lb, 0, digits + 25)
        y1 = _mp_anchor(T, ua1, lb1, 0, digits + 25)
        pr = propagate_recurrence(rec, {0: y0, 1: y1}, N, digits=digits + 5)
    out.mp_value = pr.value
    out.crosscheck["propagation"] = pr.method
    if pr.crosscheck is not None:
        out.crosscheck["olver_vs_miller"] = float(pr.crosscheck)

    def f(dd):
        P = dd + int(loss0) + 10
        bits = int(P * 3.33) + 20
        b0 = _ball(e0, P)
        b1 = _ball(e1, P)
        return _ball_recurrence(polys, b0, b1, N, bits)
    ball, _ = _escalate(f, digits, tries=3)
    if not ball.agrees(pr.value, max(5, digits - 8)) and not ball.contains(_mp_qqi(pr.value)):
        # the interval product is a rigorous enclosure by itself (exact coefficients, outward rounding); a
        # floating-point Olver/forward value outside it is a wrong heuristic, not a wrong ball
        if _acc(ball) < digits - 0.5:
            raise NoCertifiedMethod("the Olver/forward value lies outside the interval enclosure and the enclosure "
                                    "is not accurate (a-posteriori check failed)",
                                    data={"direction": p.get("direction")})
        out.crosscheck["mp_value_outside_enclosure"] = True
        out.steps.append("note: the mpmath " + str(pr.method) + " value lies outside the certified enclosure (a "
                         "heuristic failure); the enclosure is returned")
    out.ball = ball
    return out


def _mp_qqi(v):
    import mpmath as mp
    v = mp.mpc(v)
    return QQi(Fraction(str(v.real)), Fraction(str(v.imag)))


def _rec_polys(rec):
    """(A, B, C) as lists of exact QQi coefficients of polynomials in n (common denominator cleared)."""
    from .system import poly_coeffs
    from ..api import fraction, together
    n = rec.n
    den = number(1)
    for x in (rec.A, rec.B, rec.C):
        dd = fraction(together(x))[1]
        den = together(den * dd / api.gcd_poly(den, dd))
    out = []
    for x in (rec.A, rec.B, rec.C):
        pnum = together(x * den)
        cs = poly_coeffs(pnum, n)
        deg = max(cs) if cs else 0
        out.append([qqi(cs.get(k, number(0))) for k in range(deg + 1)])
    return out


def _peval(coeffs, k: int) -> QQi:
    acc = QQi(0)
    for cf in reversed(coeffs):
        acc = acc * k + cf
    return acc


def _int_polys(polys):
    """The coefficient polynomials scaled to integers (real rational coefficients), else None."""
    den = 1
    for P in polys:
        for c in P:
            if c.im != 0:
                return None
            den = den * c.re.denominator // math.gcd(den, c.re.denominator)
    return [[int(c.re * den) for c in P] for P in polys]


def _ipeval(coeffs, k: int) -> int:
    acc = 0
    for cf in reversed(coeffs):
        acc = acc * k + cf
    return acc


def _ball_recurrence_real(ipolys, y0: CBall, y1: CBall, N: int, bits: int, keep: list | None = None,
                          reverse_from: int | None = None) -> CBall:
    """The real interval recurrence in integer fixed point: y = m 2^E +- r with a common exponent E for the two
    current values; y(k+1) = -(B y(k) + C y(k-1))/A with exact integer A, B, C; floor division error 2^E and the
    propagated radii (|B| r_k + |C| r_(k-1))/|A| are added (radii rounded up to 30-bit dyadics); the mantissas
    are renormalised (right shifts add their error) to keep about ``bits`` bits."""
    A, B, C = ipolys
    big = max(abs(y0.re) + y0.re_rad, abs(y1.re) + y1.re_rad)
    E = (big.numerator.bit_length() - big.denominator.bit_length() - bits - 8) if big else -bits
    sc = Fraction(2) ** (-E)

    def enc(y):
        v = y.re * sc
        m = v.numerator // v.denominator
        return m, _up(y.re_rad + Fraction(2) ** E)
    mp_, rp = enc(y0)
    mc, rc = enc(y1)
    if keep is not None:
        keep.extend([y0, y1])
    for k in range(1, N):
        if reverse_from is None:
            a, b, c = _ipeval(A, k), _ipeval(B, k), _ipeval(C, k)
        else:                                   # u(m) = y(M - m): roles of A and C exchanged
            kk = reverse_from - k
            a, b, c = _ipeval(C, kk), _ipeval(B, kk), _ipeval(A, kk)
        if a == 0:
            raise SingularShiftOperator(f"the recurrence is singular at step {k}", data={"n": k})
        num = -(b * mc + c * mp_)
        mn = num // a
        ulp = Fraction(2) ** E if E < 0 else Fraction(1 << E)
        rn = _up((abs(b) * rc + abs(c) * rp) / abs(a) + ulp)
        mp_, rp, mc, rc = mc, rc, mn, rn
        lb = max(abs(mc), abs(mp_)).bit_length()
        if lb > bits + 40:                     # shift right: keep ~bits bits, add the truncation error
            sh = lb - bits - 8
            mc, mp_ = mc >> sh, mp_ >> sh
            E += sh
            ulp = Fraction(2) ** E if E < 0 else Fraction(1 << E)
            rc, rp = _up(rc + ulp), _up(rp + ulp)
        elif 0 < lb < bits - 40:               # shift left (exact)
            sh = bits - lb
            mc, mp_ = mc << sh, mp_ << sh
            E -= sh
        if keep is not None:
            keep.append(CBall(Fraction(mc) * (Fraction(2) ** E), 0, rc, 0))
    return CBall(Fraction(mc) * (Fraction(2) ** E), 0, rc, 0)


def _ball_recurrence(polys, y0: CBall, y1: CBall, N: int, bits: int, keep: list | None = None,
                     reverse_from: int | None = None) -> CBall:
    """y(N) from y(0), y(1) by the interval transfer-matrix product (exact multipliers, outward rounding);
    ``keep`` collects y(0..N). ``reverse_from=M`` runs u(m) = y(M - m) (backward from y(M), y(M - 1)). Real
    data go through the integer fixed-point path."""
    ip = _int_polys(polys)
    if ip is not None and y0.im == 0 and y1.im == 0 and y0.im_rad == 0 and y1.im_rad == 0:
        return _ball_recurrence_real(ip, y0, y1, N, bits, keep, reverse_from)
    A, B, C = polys
    if reverse_from is not None:
        M = reverse_from
        rev = [[_peval(C, M - k) for k in range(N + 1)], [_peval(B, M - k) for k in range(N + 1)],
               [_peval(A, M - k) for k in range(N + 1)]]
        A, B, C = ([QQi(0)], [QQi(0)], [QQi(0)])          # placeholders (tables used below)
        tab = rev
    else:
        tab = None
    prev, cur = y0, y1
    if keep is not None:
        keep.extend([y0, y1])
    for k in range(1, N):
        if tab is not None:
            a, bb, cc = tab[0][k], tab[1][k], tab[2][k]
        else:
            a, bb, cc = _peval(A, k), _peval(B, k), _peval(C, k)
        if a == QQi(0):
            raise SingularShiftOperator(f"the recurrence is singular at step {k}", data={"n": k})
        mb = -bb / a
        mc = -cc / a
        nxt = _round(CBall(mb.re, mb.im) * cur + CBall(mc.re, mc.im) * prev, bits)
        prev, cur = cur, nxt
        if keep is not None:
            keep.append(cur)
    return cur


def parameter_ladder(F, direction, N: int, digits: int = 30) -> dict:
    """Certified values F(params + n * direction), n = 0..N, of a rank-2 head (2F1, 1F1, 0F1) by ONE interval
    pass of the three-term recurrence from two Arb anchors - the case where a parameter recurrence beats N
    independent Arb evaluations. The interval pass measures its own amplification: a dominant or neutral
    solution keeps its digits; when the recurrence loses digits (a minimal solution run forward) the pass is
    repeated at a precision raised by the measured loss, and beyond 3 * digits + 50 lost digits each value is
    taken from Arb instead (``method`` says which). Returns {"values": [CBall], "method", "work_digits",
    "digits_lost"}."""
    T = _analyse(api._as_expr(F))
    if T.kind != "pfq" or T.rank != 2:
        raise UnsupportedDomainError("parameter_ladder: rank-2 pFq heads (2F1, 1F1, 0F1)")
    dvec = tuple(int(k) for k in direction)
    fn = api.hypergeometricPFQRegularized if T.reg else api.hypergeometricPFQ

    def point(n):
        return fn([x + n * k for x, k in zip(T.a, dvec[:T.p])], [y + n * k for y, k in zip(T.b, dvec[T.p:])], T.z)
    if N < 2:
        return dict(values=[_ball(point(n), digits) for n in range(N + 1)], method="arb_per_point",
                    work_digits=digits, digits_lost=0.0, reason="fewer than two steps")
    polys = _rec_polys(_rec_data(T, T.a, T.b, dvec))
    P = digits + 10
    lost = 0.0
    for _ in range(3):
        keep = []
        _ball_recurrence(polys, _ball(point(0), P), _ball(point(1), P), N, int(P * 3.33) + 20, keep)
        worst = min(_acc(v) for v in keep if not v.contains_zero()) if keep else P
        lost = max(lost, P - worst)
        if worst >= digits:
            return dict(values=keep[:N + 1], method="forward_interval", work_digits=P, digits_lost=lost,
                        reason="one forward interval pass (the measured loss is within the working precision)")
        if lost > 3 * digits + 50:
            break
        P = int(digits + lost + 15)
    # backward from two Arb anchors at the top (stable for a minimal solution): u(m) = y(N - m)
    P = digits + 10
    for _ in range(3):
        keep = []
        _ball_recurrence(polys, _ball(point(N), P), _ball(point(N - 1), P), N, int(P * 3.33) + 20, keep,
                         reverse_from=N)
        worst = min(_acc(v) for v in keep if not v.contains_zero()) if keep else P
        if worst >= digits:
            return dict(values=list(reversed(keep[:N + 1])), method="backward_interval", work_digits=P,
                        digits_lost=lost, reason="forward loses digits (minimal solution): one backward interval "
                                                 "pass from Arb anchors at n = N, N - 1")
        if P - worst > 3 * digits + 50:
            break
        P = int(digits + (P - worst) + 15)
    vals = [_ball(point(n), digits) for n in range(N + 1)]
    return dict(values=vals, method="arb_per_point", work_digits=digits, digits_lost=lost,
                reason="the forward recurrence loses too many digits (a minimal solution): Arb at each point")


# ============================================================================================== unit argument (HG4)


def _cand_unit(T: _Target, ctx, budget) -> Candidate:
    """q+1Fq (p >= 3) near z = 1: the Frobenius basis at 1 with certified connection constants (pfq_near_one)."""
    if not (T.kind == "pfq" and T.p == T.q + 1 and T.p >= 3):
        return Candidate("unit_argument", "not_applicable", "q+1Fq with p >= 3 near z = 1 (2F1: Arb and the "
                                                            "transformation graph)")
    if ctx.path is not None:
        return Candidate("unit_argument", "not_applicable", _SHEET_MSG)
    if T.zq is None:
        return Candidate("unit_argument", "not_applicable", "needs an exact (Gaussian) rational argument")
    if T.term is not None:
        return Candidate("unit_argument", "not_applicable", "terminating series (arb_direct sums it)")
    if T.zq == QQi(1):
        return Candidate("unit_argument", "not_applicable", "z = 1 itself: connection_value")
    if any(_int(x) is not None and _int(x) <= 0 for x in T.b):
        return Candidate("unit_argument", "not_applicable", "a lower parameter at a pole")
    if any(qqi(x) is None for x in (*T.a, *T.b)):
        return Candidate("unit_argument", "not_applicable", "needs exact rational parameters")
    d1 = abs(1 - T.zc)
    if not d1 < 0.5:
        return Candidate("unit_argument", "not_applicable", f"|1 - z| = {d1:.3g} >= 1/2: pfq_near_one would use the "
                                                            "principal germ (transport) here")
    cost = 6000 + 250 * ctx.digits * (1 + 0.2 * (T.p - 3))
    s = sum(T.b, number(0)) - sum(T.a, number(0))
    node1 = PlanNode("connection", "the column C of the series at 0 in the Frobenius basis at z = 1 (certified "
                                   "connection matrix 0 -> 1, cached per parameter set)",
                     identity="F = sum_j C_j y_j(1 - z) near 1 (exponents 0, 1, ..., q - 1 and s = sum b - sum a; "
                              "logarithms when s is an integer)",
                     assumptions=(f"s = {api.to_text(api.expand(s))}",), cost=cost * 0.8)
    node2 = PlanNode("transport", f"the Frobenius elements at 1 transported 1 -> z (|1 - z| = {d1:.3g} < 1/2)",
                     identity="asymptotics.pfq_near_one (Buhring/Norlund structure, certified by cpp/holonomic)",
                     branch="principal: cut z in (1, oo), continuous from below", cost=cost * 0.2)
    return Candidate("unit_argument", cost=cost, trust="numerically_enclosed", nodes=[node1, node2],
                     reason="near the singular point z = 1 the local Frobenius expansion converges fast; transport "
                            "from 0 needs many small steps there")


def _run_unit(T, c, digits, plan, crosscheck) -> _Out:
    from .asymptotics import pfq_near_one

    def f(dd):
        v = pfq_near_one(T.a, T.b, T.zq, digits=dd, crosscheck=crosscheck and dd == digits + 5)
        if T.reg:
            inv = number(1)
            for bj in T.b:
                inv = inv / api.gamma(bj)
            v = v * _ball(inv, dd + 5)
        return v
    ball, _ = _escalate(f, digits)
    out = _Out(ball, [n.text for n in c.nodes])
    if crosscheck:
        out.crosscheck["unit_argument"] = "the transport from 0 overlaps the Frobenius value at 1 (pfq_near_one)"
    return out


# ============================================================================================== divergent pFq (HG4)


def _cand_divergent(T: _Target, ctx, budget) -> Candidate:
    """p > q + 1: a value only under the summation stated with hyper_plan(..., summation=...)."""
    if not (T.kind == "pfq" and T.p > T.q + 1 and T.term is None):
        return Candidate("divergent_summation", "not_applicable", "only for divergent series (p > q + 1)")
    if ctx.summation is None:
        return Candidate("divergent_summation", "not_applicable",
                         "a divergent series has no value without a stated summation: pass summation='mb' (Mellin-"
                         "Barnes, certified for p = q + 2) or summation='borel' (heuristic) - HGE §12.7")
    if T.zq is None:
        return Candidate("divergent_summation", "not_applicable", "needs an exact (Gaussian) rational argument")
    on_stokes = T.zq.im == 0 and T.zq.re > 0
    if ctx.summation == "mb":
        if T.p != T.q + 2:
            return Candidate("divergent_summation", "not_applicable", "the MB value is implemented for p = q + 2")
        if on_stokes and ctx.direction not in ("above", "below"):
            return Candidate("divergent_summation", "not_applicable",
                             "z > 0 is on the Stokes line of the MB value: give direction='above' or 'below'")
        trust = "numerically_enclosed"
        ident = "Mellin-Barnes integral DLMF 16.5.1 with principal (-z)^s = its convergent left residue series"
    elif ctx.summation == "borel":
        trust = "heuristic"
        ident = "Borel-Laplace along the ray ph u = direction (mpmath quadrature, no error bound)"
    else:
        return Candidate("divergent_summation", "not_applicable", f"unknown summation {ctx.summation!r} ('mb', "
                                                                  "'borel')")
    cost = 2000 + 50 * ctx.digits
    node = PlanNode("summation", f"{T.name()} under summation={ctx.summation!r}" +
                    (f", direction={ctx.direction!r}" if ctx.direction is not None else ""), identity=ident,
                    assumptions=("a prescription, not a canonical value",),
                    branch="|ph(-z)| < pi (continued); lateral sums on the Stokes line", cost=cost)
    c = Candidate("divergent_summation", cost=cost, trust=trust, nodes=[node],
                  params={"summation": ctx.summation, "direction": ctx.direction},
                  reason="the summation explicitly requested (hyper_divergent)")
    return c


def _run_divergent(T, c, digits, plan, crosscheck) -> _Out:
    from .mb import hyper_divergent
    dv = hyper_divergent(T.head, summation=c.params["summation"], direction=c.params["direction"], digits=digits + 5)
    out = _Out(dv.value, [n.text for n in c.nodes] + [dv.how], trust=dv.trust)
    out.sheet = f"summation={dv.summation} ({dv.sector})"
    return out


# ============================================================================================== parameter derivatives


_FIXED_PARAMS = {"hypergeometric0F1": (0, 1), "hypergeometric1F1": (1, 1), "hypergeometric2F1": (2, 1)}


def derivative_target(e):
    """(a list, b list, z, mu orders, nu orders, z order) of a parameter-derivative node (hypergeometricPFQDerivative
    or a derivative head of hypergeometric0F1/1F1/2F1), or None."""
    if not (isinstance(e, Expr) and e.kind == "call"):
        return None
    args = list(e.args)
    if e.head.name == "hypergeometricPFQDerivative" and not e.head.orders:
        p, q = _int(args[0]), _int(args[1])
        if p is None or q is None or len(args) != 2 * p + 2 * q + 3:
            return None
        mu = [_int(x) for x in args[2:2 + p]]
        nu = [_int(x) for x in args[2 + p:2 + p + q]]
        if any(v is None for v in mu + nu):
            return None
        a = args[2 + p + q:2 + 2 * p + q]
        b = args[2 + 2 * p + q:2 + 2 * p + 2 * q]
        return a, b, args[-1], mu, nu, 0
    if e.head.orders and e.head.name in _FIXED_PARAMS:
        p, q = _FIXED_PARAMS[e.head.name]
        o = list(e.head.orders)
        return args[:p], args[p:p + q], args[-1], o[:p], o[p:p + q], o[-1]
    return None


def _plan_derivative(e, ctx) -> Plan:
    a, b, z, mu, nu, kz = derivative_target(e)
    for x in (*a, *b, z):
        if api.free_symbols(x):
            raise UnsupportedDomainError(f"hyper_plan needs numerical parameters and argument: {api.to_text(e)}")
    zq = qqi(z)
    zc = _cx(z)
    p, q = len(a), len(b)
    K = sum(mu) + sum(nu)
    nonzero = [(i, m) for i, m in enumerate(mu + nu) if m]
    cands = []
    # Arb: polarization over Arb's parameter power series (cpp/hypergeom/derivative.cpp)
    inside = p <= q or abs(zc) < 1
    if ctx.path is not None:
        cands.append(Candidate("arb_direct", "not_applicable", _SHEET_MSG))
    elif p > q + 1:
        cands.append(Candidate("arb_direct", "not_applicable", "divergent pFq (p > q + 1)"))
    elif not inside:
        cands.append(Candidate("arb_direct", "not_applicable", f"|z| = {abs(zc):.3g} >= 1: Arb's parameter series "
                                                               "of q+1Fq needs |z| < 1"))
    else:
        cost = (200 + 8 * ctx.digits) * (K + 1) ** max(1, len(nonzero))
        cands.append(Candidate("arb_direct", cost=cost, trust="numerically_enclosed",
                               nodes=[PlanNode("evaluate", f"d^{K} pFq by polarization over Arb's parameter power "
                                                           "series (acb_hypgeom_pfq_series_direct)",
                                               identity="d^alpha F = sum_v (-1)^(K-|v|) prod binom(alpha, v) "
                                                        "[t^K] F(x + v t)",
                                               branch="|z| < 1 or p <= q (the defining series)", cost=cost)],
                               reason="Arb's certified parameter series"))
    # transport of the annihilator R_k (epsilon.pfq_parameter_derivative)
    if p != q + 1:
        cands.append(Candidate("parameter_derivative", "not_applicable", "path transport of the derivative's "
                                                                         "annihilator: q+1Fq only"))
    elif (len(nonzero) != 1 or kz) and kz >= p:
        cands.append(Candidate("parameter_derivative", "not_applicable", f"z-derivative order {kz} >= {p}: "
                                                                         "differentiate the expression first"))
    elif zq is None or any(qqi(x) is None for x in (*a, *b)):
        cands.append(Candidate("parameter_derivative", "not_applicable", "needs exact rational parameters and a "
                                                                         "Gaussian rational z"))
    elif zq == QQi(1):
        cands.append(Candidate("parameter_derivative", "not_applicable", "z = 1 is a singular point"))
    elif ctx.path is not None:
        cands.append(Candidate("parameter_derivative", "not_applicable", "the principal branch only"))
    elif len(nonzero) != 1 or kz or all(qqi(x).im == 0 for x in (*a, *b)):
        # the block system of all d^beta F, beta <= alpha (mixed orders, z-derivatives below the order; for real
        # parameters also single ones: ~15x faster than the annihilator R_k, whose order grows as (k + 1) r)
        if any(qqi(x).im != 0 for x in (*a, *b)):
            cands.append(Candidate("parameter_derivative", "not_applicable", "mixed derivatives beyond the disk: "
                                                                             "real rational parameters"))
        else:
            T0 = _Target(api.hypergeometricPFQ(a, b, z), hyper_spec((list(a), list(b), z)), "pfq", p, q, False,
                         list(a), list(b), z, zq, zc, None)
            box = math.prod(m + 1 for _, m in nonzero)
            cost = 4000 + _transport_cost(T0, ctx.digits) * box ** 2 + 3000 * box * p
            orders = "".join(f"d{('a' if i < p else 'b')}{(i if i < p else i - p) + 1}^{m}" for i, m in nonzero)
            cands.append(Candidate("parameter_derivative", cost=cost, trust="numerically_enclosed",
                                   nodes=[PlanNode("system", f"the {box * p}-dimensional block system of theta^m "
                                                             f"d^beta F, beta <= ({orders}), m < {p} "
                                                             "(sum_gamma L_gamma G_(beta - gamma) = 0)",
                                                   identity="pderiv.pfq_derivative_box"),
                                          PlanNode("transport", "initial vector inside the disk (Arb's parameter "
                                                                "series), certified Pfaffian transport along the "
                                                                "principal path",
                                                   branch="principal: cut z in (1, oo), continuous from below",
                                                   cost=cost)],
                                   params={"mixed": True, "kz": kz},
                                   reason="mixed parameter derivatives beyond Arb's disk by transport of the "
                                          "derivative family (gap 2)"))
    else:
        i, m = nonzero[0]
        wrt = ("a", i) if i < p else ("b", i - p)
        T0 = _Target(api.hypergeometricPFQ(a, b, z), hyper_spec((list(a), list(b), z)), "pfq", p, q, False, list(a),
                     list(b), z, zq, zc, None)
        cost = 4000 + _transport_cost(T0, ctx.digits) * (m + 1) ** 2
        cands.append(Candidate("parameter_derivative", cost=cost, trust="numerically_enclosed",
                               nodes=[PlanNode("operator", f"the annihilator R_{m} of d^{m}F/d{wrt[0]}{wrt[1] + 1}^{m} "
                                                           "(R_k = R_(k-1)(shifted)[theta - 1] o L)",
                                               identity="epsilon.pfq_parameter_derivative"),
                                      PlanNode("transport", "certified transport of its local Frobenius data from 0 "
                                                            "along the principal path",
                                               branch="principal: cut z in (1, oo), continuous from below", cost=cost)],
                               params={"wrt": wrt, "order": m},
                               reason="parameter derivatives beyond Arb's disk by ODE transport (HG4)"))
    best = None
    for c in cands:
        if not c.ok:
            continue
        if not ctx.allowed(c.method):
            c.status, c.reason = "rejected", ctx.excluded_reason(c.method) + f" ({c.reason})"
            continue
        c.score = c.cost
        if best is None or c.score < best.score:
            best = c
    for c in cands:
        if c is best:
            c.status = "chosen"
        elif c.status == "applicable" and best is not None:
            c.reason = f"costlier than {best.method}: {c.reason}"
    plan = Plan(e, None, ctx.digits, ctx.goal, ctx.method, ctx.allow, ctx.certified, ctx.path, ctx.anchor, cands,
                best, [], signature=("derivative", p, q))
    plan.runner = _run_derivative
    return plan


def _run_derivative(plan, c, digits, crosscheck=False) -> _Out:
    e = plan.target
    steps = [n.text for n in c.nodes]
    if c.method == "arb_direct":
        b, _ = _escalate(lambda dd: ball_to_cball(api.evaluate(e, backend="arb", digits=dd)), digits, tries=2)
        return _Out(b, steps)
    from .epsilon import pfq_parameter_derivative
    a, b, z, mu, nu, kz = derivative_target(e)
    if c.params.get("mixed"):
        from .pderiv import pfq_mixed_derivative
        fa = [qqi(x).re for x in a]
        fb = [qqi(x).re for x in b]
        ball, _ = _escalate(lambda dd: pfq_mixed_derivative(fa, fb, qqi(z), mu, nu, digits=dd, kz=kz), digits,
                            tries=2)
        return _Out(ball, steps)
    ball, _ = _escalate(lambda dd: pfq_parameter_derivative(a, b, z, c.params["wrt"], c.params["order"], digits=dd),
                        digits, tries=3)
    return _Out(ball, steps)


_RUNNERS = {"arb_direct": _run_arb, "special_case": _run_special, "transformation": _run_transformation,
            "connection_value": _run_connection, "resonant_limit": _run_resonant, "asymptotic": _run_asymptotic,
            "transport": _run_transport, "parameter_shifts": _run_shifts, "mpmath": _run_mpmath,
            "unit_argument": _run_unit, "divergent_summation": _run_divergent}
