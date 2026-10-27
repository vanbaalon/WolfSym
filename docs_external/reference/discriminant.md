# discriminant

> `discriminant(f, x)`  
> the discriminant of a polynomial with respect to x.

*Module:* `wolfsymb`

## Details

- Mathematica: `Discriminant[f, x]`.
- Rational coefficients; zero exactly where f has a repeated root in x.

## Examples

### Basic examples

```python
discriminant(a*x**2 + b*x + 1, x)
```
```text
= b^2 - 4 * a
```

```python
discriminant(x**3 - a*x + b, x)
```
```text
= 4 * a^3 - 27 * b^2
```

### Scripts

```ws
discriminant(a x^2 + b x + c, x)
```
```text
b^2 - 4 * a * c
```

## Related functions

[`resultant`](resultant.md) · [`solve`](solve.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
