# seriesCoefficientAt

> `seriesCoefficientAt(s, n)`  
> the coefficient of (x - x0)^n in the truncated series s.

*Module:* `wolfsymb.script`

## Details

- Mathematica: `SeriesCoefficient[series, n]` (the form with a SeriesData argument). At or beyond the order of s the result is Indeterminate.

## Examples

### Basic examples

```ws
s := series[x -> 0](exp(x)) @ need(order(3))
seriesCoefficientAt(s, 2)
seriesCoefficientAt(s, 4)
```
```text
1/2
Indeterminate
```

## Related functions

[`bigO`](bigO.md) · [`seriesCoefficient`](seriesCoefficient.md)

## Guides

[Scripts: associations, modular linear algebra, notebook compatibility](guide-script-notebook-compat.md)
