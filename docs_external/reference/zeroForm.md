# zeroForm

> `zeroForm(eq)`  
> the expression lhs - rhs of an equation (an expression is returned as is).

*Module:* `wolfsymb.script`

## Details

- The zero form of an equation, as used by `check` and `solve`: `zeroForm(x = y)` is `x - y`.

## Examples

### Basic examples

```ws
zeroForm(x = y)
zeroForm(x^2 = 4)
```
```text
x - y
x^2 - 4
```

### Scope

```ws
zeroForm(x + 1)
```
```text
x + 1
```

## Related functions

[`solveFor`](solveFor.md) · [`solve`](solve.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
