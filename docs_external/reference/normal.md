# normal

> `normal(s)`  
> the polynomial part of a series object, as an ordinary expression.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `Normal[series]`. Turns the result of `series[x -> a](e)` into a plain expression without the O term; any other value (not a series) is returned unchanged.

## Examples

### Basic examples

```ws
s := series[x -> 0](exp(x))
normal(s)
```
```text
x^6 / 720 + x^5 / 120 + x^4 / 24 + x^3 / 6 + x^2 / 2 + x + 1
```

### Scope

```ws
normal(series[x -> 0](1/(1 - x)))
normal(x + 1)
```
```text
x^6 + x^5 + x^4 + x^3 + x^2 + x + 1
x + 1
```

## Related functions

[`series`](series.md) · [`seriesCoefficient`](seriesCoefficient.md) · [`taylorCoefficient`](taylorCoefficient.md)

## Guides

[Scripts: mathematics, matrices and geometry](guide-script-math.md)
