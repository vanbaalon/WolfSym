"""hyper_eval (HG-07): certified values of hypergeometric expressions through the representation planner, as a
HyperResult with a trust label, the plan (``plan.explain()``), the sheet/path and warnings
(docs/hypergeom-contract.md §3; the planner: hypergeom/planner.py).

Every head with numerical parameters is planned (Arb direct, special case, 2F1 transformation, parameter shifts
from an anchor, ODE transport, asymptotic or convergent expansions, resonant limits, the value at z = 1 by a
connection matrix); expressions that combine heads linearly are evaluated head by head and combined in ball
arithmetic. Certified mode never returns an unenclosed value: it raises NoCertifiedMethod (or ParameterPole at a
genuine pole); ``certified=False`` admits heuristic values (trust ``heuristic``, warning W_HEURISTIC).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

from .. import api
from ..errors import NoCertifiedMethod
from .special import describe

__all__ = ["HyperResult", "EvalPlan", "hyper_eval", "hyper_eval_batch", "TRUST_LEVELS"]

TRUST_LEVELS = ("symbolically_certified", "numerically_enclosed", "numerically_crosschecked", "heuristic")


@dataclass
class EvalPlan:
    """The steps of a simple evaluation (exact folds, Arb on a head-free expression, germs); ``explain()`` is the
    readable form. Planned heads carry a planner.Plan instead."""

    steps: list = field(default_factory=list)
    precision_digits: int = 0

    def explain(self) -> str:
        lines = [f"{i + 1}. {s}" for i, s in enumerate(self.steps)]
        if self.precision_digits:
            lines.append(f"precision: {self.precision_digits} digits requested (Arb escalates the working precision "
                         "until the ball is that accurate)")
        return "\n".join(lines)


@dataclass
class MultiPlan:
    """The plans of the heads of an expression and how they are combined."""

    plans: list
    combination: str
    digits: int = 0

    def explain(self) -> str:
        out = [f"expression with {len(self.plans)} hypergeometric heads: {self.combination}"]
        for i, p in enumerate(self.plans):
            out.append(f"--- head {i + 1}")
            out.append(p.explain())
        return "\n".join(out)

    @property
    def method(self):
        ms = sorted({p.method for p in self.plans if p.method})
        return ms[0] if len(ms) == 1 else ms


@dataclass
class HyperResult:
    """value (a Ball, or an exact Expr when the expression folded to a number), trust (TRUST_LEVELS), plan (with
    explain()), digits, sheet ("principal" or the sheet of the path), path, warnings (message codes), enclosure (the
    exact CBall behind the Ball), relation (the exact identity used, when the route has one), method, crosscheck."""

    value: object
    trust: str
    plan: object
    digits: int
    sheet: str = "principal"
    path: object = None
    warnings: list = field(default_factory=list)
    exact: object = None
    enclosure: object = None
    relation: object = None
    method: str = ""
    crosscheck: dict = field(default_factory=dict)

    def equals_exact(self, v) -> bool:
        """True when the value is exact (symbolically certified) and equal to v."""
        if self.exact is None:
            return False
        return self.exact == api._as_expr(v, self.exact.context)

    def _cball(self):
        from .continuation import CBall
        from .planner import ball_to_cball, qqi
        if self.enclosure is not None:
            return self.enclosure
        if self.exact is not None:
            q = qqi(self.exact)
            if q is not None:
                return CBall(q.re, q.im)
            return ball_to_cball(api.evaluate(self.exact, backend="arb", digits=self.digits + 10))
        return None

    def overlaps(self, other) -> bool:
        """The two enclosures intersect (certified results only)."""
        a, b = self._cball(), other._cball() if isinstance(other, HyperResult) else None
        if a is None or b is None:
            return False
        return a.overlaps(b)

    def agrees_with(self, other, digits: int) -> bool:
        """Both values within relative 10^-digits of each other, the radii included (|m1 - m2| + r1 + r2 <=
        10^-digits |m1|); heuristic values compare their midpoints."""
        import mpmath as mp
        from .continuation import CBall
        a = self._cball()
        b = other._cball() if isinstance(other, HyperResult) else None
        with mp.workdps(digits + 30):
            def fr(x):
                return mp.mpf(x.numerator) / x.denominator

            def mid(r, cb):
                if cb is not None:
                    return cb.to_mpc(digits + 30), fr(cb.re_rad) + fr(cb.im_rad)
                v = r.value
                return mp.mpc(mp.mpf(v.real), mp.mpf(v.imag)), mp.mpf(0)
            m1, r1 = mid(self, a)
            if isinstance(other, HyperResult):
                m2, r2 = mid(other, b)
            elif isinstance(other, CBall):
                m2, r2 = other.to_mpc(digits + 30), fr(other.re_rad) + fr(other.im_rad)
            else:
                m2, r2 = mp.mpc(other), mp.mpf(0)
            return bool(abs(m1 - m2) + r1 + r2 <= mp.mpf(10) ** (-digits) * abs(m1))

    def explain(self) -> str:
        return self.plan.explain() if self.plan is not None else ""

    def __repr__(self):
        return f"HyperResult(value={self.value!r}, trust={self.trust!r}, digits={self.digits}, method={self.method!r})"


def _int_expr(e):
    if e.kind != "number":
        return None
    try:
        v = e.to_python()
    except TypeError:
        return None
    return int(v) if v == int(v) else None


def _head_step(e) -> str:
    d = describe(e)
    upper, lower, z, reg, tricomi = d
    text = api.to_text(e)
    if tricomi:
        return f"{text}: acb_hypgeom_u (principal branch, cut z in (-inf, 0])"
    ns = [-v for v in (_int_expr(a) for a in upper) if v is not None and v <= 0]
    poles = [-v for v in (_int_expr(b) for b in lower) if v is not None and v <= 0]
    if ns and min(ns) <= 20000:
        return f"{text}: terminating series of degree {min(ns)}, summed exactly term by term in ball arithmetic"
    p, q = len(upper), len(lower)
    if not reg and poles:
        return f"{text}: a lower-parameter pole (ParameterPole); the regularized form is finite"
    if (p, q) == (0, 1):
        return f"{text}: acb_hypgeom_0f1" + (" (regularized)" if reg else "")
    if (p, q) == (1, 1):
        return f"{text}: acb_hypgeom_1f1" + (" (regularized)" if reg else "")
    if (p, q) == (2, 1):
        if z == api._as_expr(1, z.context):
            return f"{text}: Gauss's sum Gamma(c) Gamma(c-a-b)/(Gamma(c-a) Gamma(c-b)) (diverges unless Re(c-a-b) > 0)"
        a, b = upper
        c = lower[0]
        flags = [name for name, d in (("AB", a - b), ("AC", a - c), ("BC", b - c), ("ABC", a + b - c))
                 if _int_expr(d) is not None]
        return (f"{text}: acb_hypgeom_2f1" + (" (regularized)" if reg else "") +
                (f" with the exact-integer-difference flags {', '.join(flags)}" if flags else "") +
                "; transformations and continuation chosen by Arb (cut z in (1, inf), continuous from below)")
    if (p, q) == (1, 0):
        return f"{text}: (1 - z)^(-a), principal power (continuous from below on z > 1)"
    if p > q + 1:
        return f"{text}: a divergent series (p > q + 1) without a stated summation: no certified method (HG4)"
    tail = "acb_hypgeom_pfq" + (" (regularized)" if reg else "")
    if reg and poles:
        tail = (f"the regularized series starts at k = {max(poles) + 1}: z^K prod (a)_K / (K! prod Gamma(b + K)) "
                f"times a ({p + 1})F({q + 1}) by acb_hypgeom_pfq")
    if p == q + 1:
        tail += "; |z| < 1 (the defining series)"
    return f"{text}: {tail}"


def _prepare(expr, z, substitutions):
    e = api._as_expr(expr)
    if substitutions:
        e = api.substitute(e, substitutions)
    heads = _heads(e)
    if z is not None:
        if any(describe(h) is None for h in heads):
            from .planner import derivative_target
            if not (len(heads) == 1 and e == heads[0] and derivative_target(e) is not None):
                raise NoCertifiedMethod("hyper_eval: z= applies to univariate heads (substitute the Appell "
                                        "arguments instead)")
            return api.rebuild(e, list(e.args[:-1]) + [api._as_expr(z, e.context)])
        args = {describe(h)[2] for h in heads}
        if len(args) == 1 and next(iter(args)).kind == "symbol":
            e = api.substitute(e, {next(iter(args)): api._as_expr(z, e.context)})
        elif len(heads) == 1 and e == heads[0]:
            e = api.rebuild(e, list(e.args[:-1]) + [api._as_expr(z, e.context)])
        else:
            raise NoCertifiedMethod("hyper_eval: z= needs one hypergeometric head or a common symbolic argument")
    return e


def hyper_eval(expr, z=None, digits: int = 30, substitutions=None, *, certified: bool = True, path=None,
               method: str = "auto", goal: str = "certified", allow=None, anchor="auto", plan=None,
               cache: bool = False, crosscheck: bool = False, summation: str | None = None,
               direction=None, convention: str = "principal") -> HyperResult:
    """Evaluate a hypergeometric expression through the representation planner (hypergeom.planner).

    Returns a HyperResult: ``value`` (a certified Ball, or the exact number when the expression folds),
    ``trust``, ``plan`` (``plan.explain()`` lists the chosen route and why the alternatives were rejected),
    ``sheet``/``path`` (a path continues the principal germ along it: the value on that sheet), ``warnings``
    (W_HEURISTIC, W_NEAR_SINGULAR), ``enclosure`` (exact CBall), ``relation`` (the identity used, when exact).

    ``z`` sets the heads' argument; ``substitutions`` maps symbols to values first; ``method``, ``goal``,
    ``allow``, ``anchor``, ``cache``: see hyper_plan; ``plan`` replays a recorded Plan; ``crosscheck=True`` adds
    independent checks (Euler quadrature of a shift anchor, the symbolic certificate, the resonant formula).
    ``summation`` ("mb" or "borel") and ``direction``: the only way to a value of a divergent pFq (p > q + 1).
    Appell heads (appellF1..F4) and parameter-derivative nodes (hypergeometricPFQDerivative, derivative heads of
    0F1/1F1/2F1) are planned by their own graphs (hyper_plan); ``convention="mathematica"`` selects Mathematica's
    AppellF3 where its rule is known (appell.plan_appell; default "principal").
    ``certified=True`` (default) never returns an unenclosed value: NoCertifiedMethod is raised when no certified
    route exists; ``certified=False`` admits a heuristic value (trust "heuristic", warning W_HEURISTIC).
    Raises errors.ParameterPole at a pole of the ordinary function."""
    from .planner import hyper_plan, Plan
    if isinstance(plan, Plan):
        return plan.execute(digits if digits != 30 else plan.digits, crosscheck=crosscheck)
    e = _prepare(expr, z, substitutions)
    if e.kind == "number":
        ep = EvalPlan(precision_digits=digits)
        ep.steps.append(f"the expression folds exactly to {api.to_text(e)} (L0 rules: z = 0, a zero upper "
                        "parameter, 1/Gamma at a lower pole for the regularized forms)")
        return HyperResult(value=e, trust="symbolically_certified", plan=ep, digits=digits, exact=e,
                           method="exact")
    heads = _heads(e)
    opts = dict(digits=digits, method=method, goal=goal, allow=allow, certified=certified, path=path, anchor=anchor,
                cache=cache)
    if summation is not None or direction is not None:
        opts.update(summation=summation, direction=direction)
    if convention != "principal":
        opts.update(convention=convention)
    if not heads:
        ep = EvalPlan(steps=["no hypergeometric head: Arb evaluation of the expression"], precision_digits=digits)
        ball = api.evaluate(e, backend="arb", digits=digits)
        trust = "numerically_enclosed" if ball.certified else "heuristic"
        return HyperResult(value=ball, trust=trust, plan=ep, digits=digits,
                           warnings=[] if ball.certified else ["W_HEURISTIC"], method="arb_direct")
    if len(heads) == 1 and e == heads[0]:
        p = hyper_plan(e, **opts)
        p.crosscheck = crosscheck
        return p.execute(digits if goal != "fast_float" else p.digits, crosscheck=crosscheck)
    return _eval_combination(e, heads, opts, crosscheck)


def _eval_combination(e, heads, opts, crosscheck) -> HyperResult:
    """e = sum_i c_i h_i + r with head-free c_i, r: per-head plans, combined in ball arithmetic (or one Arb call when
    every head goes to Arb directly)."""
    from .planner import hyper_plan, ball_to_cball, cball_to_ball
    from .continuation import CBall
    digits = opts["digits"]
    if opts.get("path") is not None:
        raise NoCertifiedMethod("a path applies to a single head")
    plans = [hyper_plan(h, **opts) for h in heads]
    if all(p.method == "arb_direct" for p in plans):
        ball = api.evaluate(e, backend="arb", digits=digits)
        mp_ = MultiPlan(plans, "every head by Arb directly: one Arb evaluation of the whole expression", digits)
        trust = "numerically_enclosed" if ball.certified else "heuristic"
        return HyperResult(value=ball, trust=trust, plan=mp_, digits=digits,
                           warnings=[] if ball.certified else ["W_HEURISTIC"], method="arb_direct")
    syms = [api.symbol(f"hghead{i}") for i in range(len(heads))]
    f = e
    for h, s in zip(heads, syms):
        f = api.replace(f, h, s)
    f = api.expand(f)
    zero = {s: 0 for s in syms}
    coeffs = [api.diff(f, s) for s in syms]
    if any(api.free_symbols(c) & set(syms) for c in coeffs):
        raise NoCertifiedMethod("hyper_eval: only linear combinations of heads are combined when a head needs a "
                                "route other than Arb (evaluate the heads separately)")
    rest = api.substitute(f, zero)
    total = CBall(0)
    warnings, trust = [], "numerically_enclosed"
    for p, cf in zip(plans, coeffs):
        r = p.execute(digits + 5)
        if r.enclosure is None:
            raise NoCertifiedMethod("a head has no enclosure: the combination cannot be certified")
        cb = ball_to_cball(api.evaluate(cf, backend="arb", digits=digits + 10)) if cf != 1 else CBall(1)
        total = total + cb * r.enclosure
        warnings += r.warnings
    if not (rest.kind == "number" and rest == 0):
        total = total + ball_to_cball(api.evaluate(rest, backend="arb", digits=digits + 10))
    mp_ = MultiPlan(plans, "sum of coefficient x head values in ball arithmetic", digits)
    return HyperResult(value=cball_to_ball(total, digits), trust=trust, plan=mp_, digits=digits,
                       warnings=sorted(set(warnings)),
                       enclosure=total, method=mp_.method if isinstance(mp_.method, str) else "combination")


def hyper_eval_batch(exprs, digits: int = 30, **kw) -> list:
    """hyper_eval over many expressions with the plan cache on (H-B17): nearby inputs with the same signature
    (region, integer-difference flags, options) reuse the method of the first plan instead of planning again."""
    kw.setdefault("cache", True)
    return [hyper_eval(e, digits=digits, **kw) for e in exprs]


def _heads(e) -> list:
    out, seen, stack = [], set(), [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call" and (describe(n) is not None or _other_head(n)):
            out.append(n)
            if _other_head(n):
                continue
        if n.kind in ("call", "add", "mul", "pow"):
            stack.extend(n.args)
    return out


def _other_head(n) -> bool:
    """Appell heads and parameter-derivative nodes: planned as units (hyper_plan), not descended into."""
    from .appell import is_appell
    from .planner import derivative_target
    return is_appell(n) or derivative_target(n) is not None
