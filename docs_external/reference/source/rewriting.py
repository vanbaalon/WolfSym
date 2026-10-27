"""Reference sources: the C++ rewriting engine (core plan C9)."""

from build_reference import entry

G = ["rewriting"]
M = "wolfsymb.rewrite"

GUIDE = dict(
    name="rewriting",
    title="Rules and rewriting",
    summary="""
Rewriting with pattern rules, run by a C++ engine on the hash-consed expression DAG. `rewrite(e, rules)`
applies the rules once, outermost first, like `e /. rules`; `rewriteFixpoint(e, rules)` repeats until nothing
changes and reports a cycle or an exhausted budget as `E_REPLACE_LIMIT`. The rules are the same pattern rules
as in `e /. f(?x) -> g(x)`.

Matching. Sums and products are orderless and flat: `?a + ?b` matches `x + y + z` three ways (`?b` takes the
rest), and `?a + ?r...` and `?a + ?r...?` bind the leftover terms of a sum or product to a sequence. A name used
twice must bind equal subexpressions. Every solution is tried in a fixed order until the condition of the rule
holds. Rules and conditions must be pure: results are memoised per expression node, so an expression that occurs
many times is rewritten once.

Python. `wolfsymb.rewrite` offers the same engine with a pattern builder (`blank`, `seq`, `call`, `Rule`,
`rewrite`, `rewrite_fixpoint`, `matches`) and typed blanks (`blank("n", type="integer")`), head and kind
constraints and callback tests, which the script syntax does not have.
""",
    sections=[("Rewriting", ["rewrite", "rewriteFixpoint"])],
)

GUIDE["tutorial"] = """
Use rules when a calculation needs a replacement that `simplify` does not know: a Ward identity, a contraction
rule, a change of variables. The rule is written once and applied with `e /. rule` semantics, on sums and products
in any order.

```ws
rewrite(sin(x)^2 + sin(y)^2, sin(?t)^2 -> 1 - cos(t)^2)
rewriteFixpoint(exp(a) * exp(b) * exp(c), exp(?x) * exp(?y) -> exp(x + y))
```

See also: [Special values](guide-special-values.md), a registry of exact rules that `simplify` applies for you,
and [Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md).
"""

ENTRIES = [
    entry("rewrite", [("rewrite(e, rule)", "e with the rule applied once, outermost first."),
                      ("rewrite(e, {rule1, rule2, ...})", "the first rule that matches at a node fires; a replaced node is not searched again.")],
          module=M, impl="wolfsymb.rewrite.script_rewrite", aliases=["ReplaceAll"], guides=G,
          details=["Mathematica: `ReplaceAll`. Sums and products are visited through their terms and factors (the `2*x` in `2*x + y` is a node), "
                   "and rebuilt with the exact constructors, so the result is in canonical form. A rule `f(?x) -> rhs` evaluates `rhs` with the "
                   "bindings of the first match; a rule `a -> b` between expressions replaces `a` literally. "
                   "The engine is the C++ matcher of `wolfsymb.rewrite`; it agrees with `e /. rules` on the patterns of the script language."],
          examples={"Basic examples": ["%ws\nrewrite(sin(x)^2 + sin(y)^2, sin(?t)^2 -> 1 - cos(t)^2)",
                                       "%ws\nrewrite(f(a, b, c), f(?x, ?r...) -> g(r))"],
                    "Scope": ["%ws\nrewrite(a + b + c, ?x + ?y -> w(x, y))",
                              "%ws\nrewrite(f(1) + g(2), {f(?n) -> n, g(?n) -> 2 n})"],
                    "Properties and relations": ["%ws\nrewrite(sin(x)^2, sin(?t)^2 -> 1 - cos(t)^2) = sin(x)^2 /. (sin(?t)^2 -> 1 - cos(t)^2)"],
                    "Possible issues": ["%ws\nrewrite(f(x), f(?a) -> f(f(a)))"]},
          related=["rewriteFixpoint", "cases", "matchQ"]),
    entry("rewriteFixpoint", [("rewriteFixpoint(e, rule)", "e rewritten until it no longer changes."),
                              ("rewriteFixpoint(e, {rules}, maxSteps)", "with a budget of maxSteps passes (default 65536).")],
          module=M, impl="wolfsymb.rewrite.script_rewrite_fixpoint", aliases=["ReplaceRepeated"], guides=G,
          errors={"E_REPLACE_LIMIT": "the rules cycle (the message gives the period) or maxSteps passes did not reach a fixed point."},
          details=["Mathematica: `ReplaceRepeated`. Each pass is `rewrite`. Cycles are found exactly: every intermediate expression is a "
                   "node of the hash-consed DAG, so a repeated state is a repeated node. Memoisation is shared between passes, so "
                   "unchanged subexpressions cost nothing after the first pass. With the two rules `sin(?t)^2 -> 1 - cos(t)^2` and "
                   "`cos(?t)^2 -> 1 - sin(t)^2` the expression `sin(x)^2` returns to itself after two passes: the call raises "
                   "`E_REPLACE_LIMIT` (cycle, period 2). A rule that never settles, such as `f(?a) -> f(f(a))`, raises it when the budget is spent."],
          examples={"Basic examples": ["%ws\nrewriteFixpoint(f(1, 2, 3, 4), f(?a, ?b, ?r...?) -> f(a + b, r))",
                                       "%ws\nrewriteFixpoint(exp(a) * exp(b) * exp(c), exp(?x) * exp(?y) -> exp(x + y))"],
                    "Possible issues": ["%ws\nr1 := sin(?t)^2 -> 1 - cos(t)^2\nr2 := cos(?t)^2 -> 1 - sin(t)^2\nrewriteFixpoint(sin(x)^2, r1)"]},
          related=["rewrite", "cases"]),
]
