# residue

> `residue(f, {x, x0})`  
> the residue of f at x = x0: the coefficient of (x - x0)^-1 in its Laurent series.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Residue[f, {x, x0}]`. From the series of f at x0 (poles of any order).

## Examples

### Basic examples

```ws
residue(1/(x (x - 1)), {x, 0})
residue(exp(x)/(x - 1)^2, {x, 1})
residue(cos(x)/x^3, {x, 0})
```
```text
-1
exp(1)
-1/2
```

## Related functions

[`series`](series.md) · [`limit`](limit.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
