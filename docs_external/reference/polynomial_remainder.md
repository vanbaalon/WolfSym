# polynomial_remainder

> `polynomial_remainder(p, q, x)`  
> the remainder of the division of p by q in x.
>
> `polynomial_remainder(p, q, x, modulus=p)`  
> the remainder over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialRemainder[p, q, x]`. See `polynomial_quotient_remainder`.

## Examples

### Basic examples

```python
polynomial_remainder(x**3 + 2*x + 1, x**2 - 1, x)
```
```text
= 3 * x + 1
```

### Options

```python
polynomial_remainder(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)
```
```text
= 1
```

### Scripts

```ws
polynomialRemainder(x^3 + 2 x + 1, x^2 - 1, x)
```
```text
3 * x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Related functions

[`polynomial_quotient_remainder`](polynomial_quotient_remainder.md) · [`polynomial_quotient`](polynomial_quotient.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
