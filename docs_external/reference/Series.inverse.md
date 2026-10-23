# Series.inverse

> `s.inverse(y)`  
> the series of the inverse function x(y) at y = b₀, for s = b₀ + b₁(x − a) + … with b₁ ≠ 0.

*Module:* `wolfsymb`

## Details

- Same as `inverse_series(s, y)`; see there.

## Examples

### Basic examples

```python
series(sin(x), x, 0, 5).inverse(y)
```
```text
= y + y^3 / 6 + 3 * y^5 / 40 + O(y^6)
```

```python
series(exp(x), x, 0, 4).inverse(y)
```
```text
= y - 1 - (y - 1)^2 / 2 + (y - 1)^3 / 3 - (y - 1)^4 / 4 + O((y - 1)^5)
```

## Related functions

[`inverse_series`](inverse_series.md) · [`Series`](Series-class.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
