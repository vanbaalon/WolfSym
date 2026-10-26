# Series.truncate

> `s.truncate()`  
> the series without its O-term, as an expression (prefactor included).
>
> `s.normal()`  
> the same (Mathematica's `Normal`).

*Module:* `wolfsymb`

## Details

- The prefactor (x^α, exp(P)) is multiplied back in; only the O-term is dropped. Script `normal(s)` does the same.

## Examples

### Basic examples

```python
series(exp(x), x, 0, 4).truncate()
```
```text
= x^4 / 24 + x^3 / 6 + x^2 / 2 + x + 1
```

```python
series(gamma(u), u, oo, 1).normal()
```
```text
= sqrt(2) * sqrt(pi) * exp(u * (log(u) - 1)) / sqrt(u)
```

### Scope

```python
series(sin(x), x, pi/4, 2).truncate()
```
```text
= sqrt(2) * (x - pi / 4) / 2 - sqrt(2) * (x - pi / 4)^2 / 4 + sqrt(2) / 2
```

## Related functions

[`Series`](Series-class.md) · [`asymptotic`](asymptotic.md) · [`SeriesSum`](SeriesSum.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
