# taylorCoefficient

> `taylorCoefficient(e, x, a, n)`  
> the coefficient of (x - a)^n in the Taylor series of e at x = a.

*Module:* `wolfsymb.script`

## Details

- The same as `seriesCoefficient(e, {x, a, n})` with the arguments spread out. The coefficient is exact: `taylorCoefficient(exp(x), x, 1, 2)` is e/2.

## Examples

### Basic examples

```ws
taylorCoefficient(sin(x), x, 0, 3)
taylorCoefficient(exp(x), x, 1, 2)
```
```text
-1/6
exp(1) / 2
```

### Scope

```ws
taylorCoefficient(1/(1 + x^2), x, 0, 4)
```
```text
1
```

## Related functions

[`seriesCoefficient`](seriesCoefficient.md) · [`series`](series.md) · [`normal`](normal.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
