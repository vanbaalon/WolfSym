# resultant

> `resultant(f, g, x)`  
> the resultant of two polynomials with respect to x.

*Module:* `wolfsymb`

## Details

- Mathematica: `Resultant[f, g, x]`.
- Rational coefficients; other symbols are kept (FLINT `fmpq_mpoly_resultant`).
- It vanishes exactly where f and g, as polynomials in x, have a common root (or both leading coefficients vanish).

## Examples

### Basic examples

```python
resultant(x**2 - a, x - b, x)
```
```text
= b^2 - a
```

```python
resultant(x**2 + y**2 - 1, x - y, x)
```
```text
= 2 * y^2 - 1
```

### Scripts

```ws
resultant(x^2 - a, x - b, x)
```
```text
b^2 - a
```

## Related functions

[`discriminant`](discriminant.md) · [`gcd_poly`](gcd_poly.md) · [`solve`](solve.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
