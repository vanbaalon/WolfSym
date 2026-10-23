# Series.coefficient

> `s.coefficient(k)`  
> the coefficient of t^k (k an integer or a Fraction), like Mathematica's `SeriesCoefficient`.

*Module:* `wolfsymb`

## Details

- At infinity, k is the exponent of 1/x: `coefficient(2)` is the coefficient of 1/x².
- An exponent that is not a multiple of 1/den gives 0; an exponent at or beyond the remainder raises `UnsupportedDomainError`.
- With a prefactor, the coefficient is that of the series part.

## Examples

### Basic examples

```python
series(atan(x), x, 0, 7).coefficient(5)
```
```text
= 1/5
```

```python
series(sqrt(1 + x), x, 0, 4).coefficient(3)
```
```text
= 1/16
```

### Scope

```python
series(sqrt(x + x**2), x, 0, 3).coefficient(Fraction(3, 2))
```
```text
= 1/2
```

```python
series(gamma(u), u, oo, 3).coefficient(Fraction(3, 2))
```
```text
= sqrt(2) * sqrt(pi) / 12
```

```python
series(zeta(1 + x), x, 0, 3).coefficient(2)
```
```text
= stieltjesGamma(2) / 2
```

### Possible issues

```python
# raises: beyond the computed order
series(sin(x), x, 0, 3).coefficient(5)
```
```text
! UnsupportedDomainError: series: the coefficient lies beyond the computed order
```

## Related functions

[`Series`](Series-class.md) · [`Series.terms`](Series.terms.md) · [`derivatives_at`](derivatives_at.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
