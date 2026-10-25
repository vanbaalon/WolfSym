# seriesCoefficient

> `seriesCoefficient(e, {x, a, n})`  
> the coefficient of (x - a)^n in the Taylor expansion of e about x = a.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `SeriesCoefficient[e, {x, a, n}]`; only the Taylor case of a non-negative integer n is supported (no Puiseux or negative orders). Equivalent to `taylorCoefficient(e, x, a, n)`.

## Examples

### Basic examples

```ws
seriesCoefficient(exp(x), {x, 0, 3})
seriesCoefficient(1/(1 - x), {x, 0, 5})
```
```text
1/6
1
```

### Scope

```ws
seriesCoefficient(sin(x), {x, 0, 3})
seriesCoefficient(log(x), {x, 1, 2})
```
```text
-1/6
-1/2
```

## Related functions

[`taylorCoefficient`](taylorCoefficient.md) · [`series`](series.md) · [`normal`](normal.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
