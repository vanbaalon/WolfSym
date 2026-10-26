# Series.terms

> `s.terms()`  
> the nonzero terms as a list of (exponent, coefficient), exponents as Fractions.

*Module:* `wolfsymb`

## Details

- Exponents are powers of (x − a), or of 1/x for an expansion at ∞; a prefactor x^α or exp(P) is not included (it multiplies every term). Only the terms below the O-term are listed; `Series.coefficient` reads one exponent.

## Examples

### Basic examples

```python
series(atan(x), x, 0, 7).terms()
```
```text
= [(Fraction(1, 1), 1), (Fraction(3, 1), -1/3), (Fraction(5, 1), 1/5), (Fraction(7, 1), -1/7)]
```

```python
series(sqrt(x + x**2), x, 0, 3).terms()
```
```text
= [(Fraction(1, 2), 1), (Fraction(3, 2), 1/2), (Fraction(5, 2), -1/8)]
```

## Related functions

[`Series`](Series-class.md) · [`Series.coefficient`](Series.coefficient.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
