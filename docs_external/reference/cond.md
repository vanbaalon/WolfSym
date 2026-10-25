# cond

> `cond(f(x), x > 0) := body`  
> a definition of f that applies only when the guard holds.

*Module:* `wolfsymb.script`

## Details

- `cond` only appears on the left of a definition; it is a guard, not Mathematica's `Which`. Clauses are tried in order; a call for which no clause matches stays unevaluated.
- Use `if` to choose between values in an expression.

## Examples

### Basic examples

```ws
cond(root(x), x > 0) := sqrt(x)
cond(root(x), x < 0) := I sqrt(-x)
root(4)
root(-4)
root(0)
```
```text
2
2 * I
root(0)
```

### Several arguments

```ws
cond(big(x, y), x > y) := x
cond(big(x, y), x <= y) := y
big(3, 7)
big(9, 2)
```
```text
7
9
```

## Related functions

[`if`](if.md) · [`operators`](operators.md)

## Guides

[Scripts: the language](guide-script-language.md)
