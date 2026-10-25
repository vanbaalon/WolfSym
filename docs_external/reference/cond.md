# cond

> `cond(f(x), x > 0) := body`  
> a definition of f that applies only when the guard holds.

*Module:* `wolfsymb.script`

## Details

- `cond` only appears on the left of a definition; it is a guard, not Mathematica's `Which`. Clauses are tried in order; a call for which no clause matches stays unevaluated.
- A guard that cannot be decided for a symbolic argument does not fire (`h(y)` stays unevaluated). A general clause `f(n) := 1` matches every argument, symbolic ones included, so a guarded clause added after it is never reached: put guarded clauses first.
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

### Undecided guard

```ws
cond(h(x), x > 0) := 2
h(3)
h(-3)
h(y)
```
```text
2
h(-3)
h(y)
```

### General clause

```ws
sgn(0) := 0
sgn(n) := 1
cond(sgn(x), x > 0) := 2
sgn(x)
sgn(-3)
```
```text
1
1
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
