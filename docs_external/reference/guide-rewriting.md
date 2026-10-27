# Rules and rewriting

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

## Rewriting

- [`rewrite`](rewrite.md) — e with the rule applied once, outermost first.
- [`rewriteFixpoint`](rewriteFixpoint.md) — e rewritten until it no longer changes.

## Tutorial

Use rules when a calculation needs a replacement that `simplify` does not know: a Ward identity, a contraction
rule, a change of variables. The rule is written once and applied with `e /. rule` semantics, on sums and products
in any order.

```ws
rewrite(sin(x)^2 + sin(y)^2, sin(?t)^2 -> 1 - cos(t)^2)
rewriteFixpoint(exp(a) * exp(b) * exp(c), exp(?x) * exp(?y) -> exp(x + y))
```

See also: [Special values](guide-special-values.md), a registry of exact rules that `simplify` applies for you,
and [Radicals and Gamma ratios in simplify](guide-simplification-radicals-gamma.md).
