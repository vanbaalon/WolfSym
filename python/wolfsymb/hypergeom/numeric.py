"""hyper_eval (HG-01, initial version): certified values of hypergeometric expressions through the heads' Arb
evaluation, as a HyperResult with a trust label and a plan (docs/hypergeom-contract.md §3).

The plan states what the C++ evaluator does for each head (cpp/hypergeom/numeric.cpp): the Arb routine and
its flags, the exact polynomial sum of a terminating series, Gauss's sum at z = 1, the shift that starts a
regularized series at its first nonzero term, or why no certified method exists (continuation of q+1Fq for
|z| >= 1 and divergent p > q + 1 series are HG3/HG4 work).
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .. import api
from ..errors import NoCertifiedMethod
from .special import describe

__all__ = ["HyperResult", "EvalPlan", "hyper_eval", "TRUST_LEVELS"]

TRUST_LEVELS = ("symbolically_certified", "numerically_enclosed", "numerically_crosschecked", "heuristic")


@dataclass
class EvalPlan:
    """The steps of an evaluation; ``explain()`` is the readable form."""

    steps: list = field(default_factory=list)
    precision_digits: int = 0

    def explain(self) -> str:
        lines = [f"{i + 1}. {s}" for i, s in enumerate(self.steps)]
        if self.precision_digits:
            lines.append(f"precision: {self.precision_digits} digits requested (Arb escalates the working precision "
                         "until the ball is that accurate)")
        return "\n".join(lines)


@dataclass
class HyperResult:
    """value (a Ball, or an exact Expr when the expression folded to a number), trust (TRUST_LEVELS), plan,
    sheet ("principal"), digits, warnings (message codes)."""

    value: object
    trust: str
    plan: EvalPlan
    digits: int
    sheet: str = "principal"
    path: object = None
    warnings: list = field(default_factory=list)
    exact: object = None

    def equals_exact(self, v) -> bool:
        """True when the value is exact (symbolically certified) and equal to v."""
        if self.exact is None:
            return False
        return self.exact == api._as_expr(v, self.exact.context)

    def __repr__(self):
        return f"HyperResult(value={self.value!r}, trust={self.trust!r}, digits={self.digits})"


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
        tail += "; only |z| < 1 (continuation of q+1Fq: HG3/HG4)"
    return f"{text}: {tail}"


def hyper_eval(expr, z=None, digits: int = 30, substitutions=None) -> HyperResult:
    """Evaluate a hypergeometric expression: a certified ball (trust ``numerically_enclosed``) by Arb through
    the heads, or the exact value when the expression folds to a number (``symbolically_certified``).

    ``z`` sets the argument of the heads (the last argument; a symbol shared by all heads, or the argument of
    the only head); ``substitutions`` maps symbols to values first. Raises errors.ParameterPole at a pole of the
    ordinary function and errors.NoCertifiedMethod where no certified method exists yet."""
    e = api._as_expr(expr)
    if substitutions:
        e = api.substitute(e, substitutions)
    heads = _heads(e)
    if z is not None:
        args = {describe(h)[2] for h in heads}
        if len(args) == 1 and next(iter(args)).kind == "symbol":
            e = api.substitute(e, {next(iter(args)): api._as_expr(z, e.context)})
        elif len(heads) == 1 and e == heads[0]:
            e = api.rebuild(e, list(e.args[:-1]) + [api._as_expr(z, e.context)])
        else:
            raise NoCertifiedMethod("hyper_eval: z= needs one hypergeometric head or a common symbolic argument")
        heads = _heads(e)
    plan = EvalPlan(precision_digits=digits)
    if e.kind == "number":
        plan.steps.append(f"the expression folds exactly to {api.to_text(e)} (L0 rules: z = 0, a zero upper "
                          "parameter, 1/Gamma at a lower pole for the regularized forms)")
        return HyperResult(value=e, trust="symbolically_certified", plan=plan, digits=digits, exact=e)
    plan.steps.extend(_head_step(h) for h in heads)
    if not heads:
        plan.steps.append("no hypergeometric head: Arb evaluation of the expression")
    ball = api.evaluate(e, backend="arb", digits=digits)
    trust = "numerically_enclosed" if ball.certified else "heuristic"
    warnings = [] if ball.certified else ["W_HEURISTIC"]
    return HyperResult(value=ball, trust=trust, plan=plan, digits=digits, warnings=warnings)


def _heads(e) -> list:
    out, seen, stack = [], set(), [e]
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n.kind == "call" and describe(n) is not None:
            out.append(n)
        if n.kind in ("call", "add", "mul", "pow"):
            stack.extend(n.args)
    return out
