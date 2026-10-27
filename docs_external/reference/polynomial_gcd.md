# polynomial_gcd

> `polynomial_gcd(f, g)`  
> the monic gcd of two polynomials over Q (multivariate).
>
> `polynomial_gcd(f, g, h, ...)`  
> the gcd of several polynomials.
>
> `polynomial_gcd(f, g, modulus=p)`  
> the gcd over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialGCD`. Over a field the gcd is defined up to a unit; WolfSymb returns the monic one (leading term in lex order of the generators), so the integer content is not kept (`polynomial_gcd(6*x, 4*x)` is `x`).
- It is `gcd_poly` extended to several arguments.

## Examples

### Basic examples

```python
polynomial_gcd(x**2 - 1, x**2 + 2*x + 1)
```
```text
= x + 1
```

```python
polynomial_gcd(x**2*y - y, x*y + y)
```
```text
= x * y + y
```

### Scope

```python
polynomial_gcd(x**2 - 1, x**2 - 3*x + 2, x**2 + 4*x - 5)
```
```text
= x - 1
```

### Options

```python
polynomial_gcd(x**2 - 1, x**2 - 3*x + 2, modulus=5)
```
```text
= x + 4
```

### Properties and relations

```python
f, g = expand((x + 1)**2*(x - 2)), expand((x + 1)*(x + 3))
d = polynomial_gcd(f, g)
(together(f/d), together(g/d))
```
```text
= (x^2 - x - 2, x + 3)
```

### Scripts

```ws
polynomialGCD(x^2 - 1, x^2 + 2 x + 1)
polynomialGCD(x^2 - 1, x^2 - 3 x + 2, modulus -> 5)
```
```text
x + 1
x + 4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Algorithms and credits

- FLINT's `fmpq_mpoly_gcd` and `nmod_mpoly_gcd` (FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/)); see `gcd_poly`.

## Related functions

[`polynomial_lcm`](polynomial_lcm.md) · [`gcd_poly`](gcd_poly.md) · [`resultant`](resultant.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
