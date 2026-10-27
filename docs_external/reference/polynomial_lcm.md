# polynomial_lcm

> `polynomial_lcm(f, g)`  
> the monic least common multiple of two polynomials over Q (multivariate).
>
> `polynomial_lcm(f, g, h, ...)`  
> the lcm of several polynomials.
>
> `polynomial_lcm(f, g, modulus=p)`  
> the lcm over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialLCM`. The monic lcm f·g/gcd(f, g); it is 0 when an argument is 0.

## Examples

### Basic examples

```python
polynomial_lcm(x**2 - 1, x**2 + 2*x + 1)
```
```text
= x^3 + x^2 - x - 1
```

```python
polynomial_lcm(x*y, y*z)
```
```text
= x * y * z
```

### Scope

```python
polynomial_lcm(x, x**2, x**3)
```
```text
= x^3
```

### Options

```python
polynomial_lcm(x**2 - 1, x**2 + 2*x + 1, modulus=3)
```
```text
= x^3 + x^2 + 2 * x + 2
```

### Properties and relations

```python
d, l = polynomial_gcd(x**2 - 1, x**2 + 2*x + 1), polynomial_lcm(x**2 - 1, x**2 + 2*x + 1)
expand(d*l)
```
```text
= x^4 + 2 * x^3 - 2 * x - 1
```

### Scripts

```ws
polynomialLCM(x^2 - 1, x^2 + 2 x + 1)
```
```text
x^3 + x^2 - x - 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Algorithms and credits

- f·g/gcd(f, g) with FLINT's multivariate gcd (FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/)), normalised to a monic polynomial.

## Related functions

[`polynomial_gcd`](polynomial_gcd.md) · [`gcd_poly`](gcd_poly.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
