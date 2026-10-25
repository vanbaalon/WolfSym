# nsolve

> `nsolve(eqs, vars)`  
> the solutions of solve(eqs, vars) with numerical values (20 digits).

*Module:* `wolfsymb.script`

## Details

- Mathematica: `NSolve[eqns, vars]`. The exact solutions of `solve`, each value evaluated with `N`; values containing other symbols stay exact.

## Examples

### Basic examples

```ws
nsolve(x^2 = 2, x)
nsolve({x + y = 1, x - y = 1/3}, {x, y})
```
```text
{{x -> 1.4142135623730950488}, {x -> -1.4142135623730950488}}
{{x -> 0.66666666666666666667, y -> 0.33333333333333333333}}
```

## Related functions

[`solve`](solve.md) · [`N`](N.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
