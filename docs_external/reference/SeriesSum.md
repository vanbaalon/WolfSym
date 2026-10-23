# SeriesSum

> `SeriesSum`  
> a sum of series with different non-analytic prefactors, returned by `series` when the terms of a sum cannot share one prefactor.

*Module:* `wolfsymb`

## Details

- `parts` lists the `Series`; iteration and `len` go over them. `truncate()` / `normal()` add the truncated parts.
- Each part has its own prefactor (for example `exp(1/x)` and `x^a`); parts with the same prefactor are merged.
- `zeta_reduce` maps over the parts.

## Examples

### Basic examples

```python
s = series(exp(1/x) + x**a + sin(x), x, 0, 3)
s
```
```text
= (x^a * (1 + O(x^4))) + (exp(1 / x) * (1 + O(x^4))) + (x - x^3 / 6 + O(x^4))
```

```python
len(s), [p.prefactor for p in s]
```
```text
= (3, [x^a, exp(1 / x), 1])
```

```python
series(exp(1/x) + x**a, x, 0, 2).truncate()
```
```text
= x^a + exp(1 / x)
```

## Related functions

[`series`](series.md) · [`Series`](Series-class.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
