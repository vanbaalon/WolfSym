# Series.map_coefficients

> `s.map_coefficients(f)`  
> a series with the same exponents and remainder and the coefficients replaced by f(c).

*Module:* `wolfsymb`

## Details

- Used for example by `zeta_reduce` on series. f must return an expression (or a number).

## Examples

### Basic examples

```python
series(exp(a * x), x, 0, 3).map_coefficients(lambda c: substitute(c, {a: 2}))
```
```text
= 1 + 2 * x + 2 * x^2 + 4 * x^3 / 3 + O(x^4)
```

```python
zeta_reduce(series(gamma(1 + x), x, 0, 3))
```
```text
= 1 - EulerGamma * x + x^2 * (pi^2 / 12 + EulerGamma^2 / 2) + x^3 * (-(pi^2) * EulerGamma / 12 - EulerGamma^3 / 6 - zeta(3) / 3) + O(x^4)
```

## Related functions

[`Series`](Series-class.md) · [`zeta_reduce`](zeta_reduce.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
