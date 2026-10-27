"""Reference sources: the special-values registry (wolfsymb.specialvalues, plan C4)."""

from build_reference import entry

G = ["special-values"]
SETUP = "x = symbol('x')\n"

GUIDE = dict(
    name="special-values",
    title="Special values",
    summary="""
Exact values of named functions at special arguments, from a registry of tabulated rules (each carries its
reference, for example DLMF 25.6.2, and is checked against Arb at 50 digits in the test suite). `special_values`
rewrites every subexpression with a known value; `simplify` calls it. Covered: ζ(2n), ζ(−n); Li_s(−1), Li₂(1/2),
Li₃(1/2), Li₂ at the golden-ratio arguments and at ±i; Bessel J, Y, I, K of half-integer order (all orders n + 1/2);
Γ at half-integers and Γ(a)Γ(1 − a); Airy functions at 0; complete elliptic K and E at k² = 1/2, −1 and the singular
values k₂, k₃; sin, cos, tan, sec, csc and cot at rational multiples of π with denominators 5, 8, 10, 12, 15, 16, 20,
24, 30, 60 (denominators 1, 2, 3, 4, 6 fold when built). Anything else stays unevaluated. Other stages add rules with
`wolfsymb.specialvalues.register`.
""",
    sections=[("Rewriting", ["special_values", "special_value"])],
)

GUIDE["tutorial"] = """
Special values turn a function evaluated at a special argument into the constant a physicist expects: the
Stefan-Boltzmann integral, the Casimir regularisation of 1 + 2 + 3 + ..., the polylogarithms in a one-loop
integral. No numerics are involved, and every rule carries its reference.

```python
from wolfsymb import *
from fractions import Fraction
special_values(gamma(4) * zeta(4))    # pi^4/15: the integral of x^3/(exp(x) - 1) over x > 0, Stefan-Boltzmann
special_values(zeta(-1))              # -1/12: the Casimir sum 1 + 2 + 3 + ...
special_values(polyLog(2, Fraction(1, 2)))   # pi^2/12 - log(2)^2/2
```

See also: [Rules and rewriting](guide-rewriting.md) to add your own rule, and
[Calculus, series, limits and numerics](guide-calculus.md) for the numerical check in ball arithmetic.
"""

ENTRIES = [
    entry("special_values", [("special_values(expr, report=False)",
                              "expr with every subexpression of known special value replaced by its exact value.")],
          summary="Rewrites every subexpression with a tabulated exact value (zeta, polylog, Bessel, Gamma, elliptic, trig).",
          details=["Bottom-up, repeated on the produced values (Li₃(−1) → −3/4 ζ(3); ζ(4) → π⁴/90). Arguments that match "
                   "no rule are left alone: ζ(3), Li₂(x), sin(π/7), besselJ(1/3, x).",
                   "`report=True` returns `{\"value\", \"applied\"}` where `applied` lists `(old, new, source)` with the reference "
                   "of each rule used. `simplify` applies `special_values` first when the expression contains a head with "
                   "registered values; it is not an L0 rule and not part of `functionExpand`.",
                   "Registry: `wolfsymb.specialvalues.register(head, matcher, value_fn, condition=None, source=..., samples=...)` "
                   "adds a rule (see the module docstring); `rules()` lists them with their sources."],
          setup=SETUP,
          examples={"Basic examples": ["special_values(zeta(2) + zeta(-1))",
                                       "special_values(polyLog(2, Fraction(1, 2)))",
                                       "special_values(besselJ(Fraction(3, 2), x))",
                                       "special_values(gamma(Fraction(1, 3))*gamma(Fraction(2, 3)))"],
                    "Scope": ["special_values(sin(pi/15))", "special_values(ellipticK(Fraction(1, 2)))",
                              "special_values(besselK(Fraction(-5, 2), x))"],
                    "Properties and relations": ["# Unknown values stay:", "special_values(zeta(3) + besselJ(Fraction(1, 3), x))",
                                                 "special_values(polyLog(3, -1), report=True)['applied']"]},
          related=["special_value", "simplify", "zeta", "polyLog", "besselJ", "gamma", "ellipticK", "trig.exact_values"],
          aliases=["specialValues"], trust="exact; every rule is checked by Arb at 50 digits", guides=G),
    entry("special_value", [("special_value(expr)", "the value of one call (or product) by the first applicable rule, else None.")],
          summary="One registry step at the top node of an expression (arguments untouched).",
          details=["Used by `special_values` and by callers that want one rewrite (the Stage 4 `FunctionExpand`)."],
          setup=SETUP,
          examples={"Basic examples": ["special_value(zeta(4))", "special_value(zeta(3)) is None"]},
          related=["special_values"], guides=G),
]

for _e in ENTRIES:
    if _e.name == "special_values":
        _e.examples.setdefault("Scripts", []).append("%ws\nspecialValues(zeta(2) + besselJ(3/2, x))")
