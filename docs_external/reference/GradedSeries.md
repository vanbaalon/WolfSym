# GradedSeries

> `GradedSeries`  
> a multivariate expansion truncated by weight, returned by `series_weighted`.

*Module:* `wolfsymb`

## Details

- `parts`: list of (weight, homogeneous part) in increasing weight, weights as Fractions; `order`: the truncation weight.
- `part(k)`: the part of weight k (0 if absent); `truncate()` / `normal()`: the sum of all parts.

## Examples

### Basic examples

```python
g = series_weighted(exp(x + y), {x: 1, y: 2}, 3)
g.parts
```
```text
= [(Fraction(0, 1), 1), (Fraction(1, 1), x), (Fraction(2, 1), x^2 / 2 + y), (Fraction(3, 1), x^3 / 6 + x * y)]
```

```python
g.part(2), g.order
```
```text
= (x^2 / 2 + y, Fraction(3, 1))
```

```python
g.truncate()
```
```text
= x^3 / 6 + x^2 / 2 + x * y + x + y + 1
```

## Related functions

[`series_weighted`](series_weighted.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
