# rewriteFixpoint

> `rewriteFixpoint(e, rule)`  
> e rewritten until it no longer changes.
>
> `rewriteFixpoint(e, {rules}, maxSteps)`  
> with a budget of maxSteps passes (default 65536).

*Module:* `wolfsymb.rewrite`

## Details

- Mathematica: `ReplaceRepeated`. Each pass is `rewrite`. Cycles are found exactly: every intermediate expression is a node of the hash-consed DAG, so a repeated state is a repeated node. Memoisation is shared between passes, so unchanged subexpressions cost nothing after the first pass. With the two rules `sin(?t)^2 -> 1 - cos(t)^2` and `cos(?t)^2 -> 1 - sin(t)^2` the expression `sin(x)^2` returns to itself after two passes: the call raises `E_REPLACE_LIMIT` (cycle, period 2). A rule that never settles, such as `f(?a) -> f(f(a))`, raises it when the budget is spent.

## Examples

### Basic examples

```ws
rewriteFixpoint(f(1, 2, 3, 4), f(?a, ?b, ?r...?) -> f(a + b, r))
```
```text
f(10)
```

```ws
rewriteFixpoint(exp(a) * exp(b) * exp(c), exp(?x) * exp(?y) -> exp(x + y))
```
```text
exp(a + b + c)
```

### Possible issues

```ws
r1 := sin(?t)^2 -> 1 - cos(t)^2
r2 := cos(?t)^2 -> 1 - sin(t)^2
rewriteFixpoint(sin(x)^2, r1)
```
```text
1 - cos(x)^2
```

## Errors

- `E_REPLACE_LIMIT`: the rules cycle (the message gives the period) or maxSteps passes did not reach a fixed point.

## Related functions

[`rewrite`](rewrite.md) · [`cases`](cases.md)

## Guides

[Rules and rewriting](guide-rewriting.md)
