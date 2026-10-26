# normal

> `normal(s)`  
> materializes packed matrices and sparse arrays, or removes a series O term.

*Module:* `wolfsymb`

## Details

- Mathematica: `Normal[series]`. Turns the result of `series[x -> a](e)` into a plain expression without the O term. PackedMatrix and SparseArray become ordinary nested lists. Lists are processed recursively; values without a normal conversion are unchanged.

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
