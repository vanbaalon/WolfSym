# polynomial_quotient

> `polynomial_quotient(p, q, x)`  
> the quotient of the division of p by q in x.
>
> `polynomial_quotient(p, q, x, modulus=p)`  
> the quotient over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialQuotient[p, q, x]`. See `polynomial_quotient_remainder`.

## Examples

### Basic examples

```python
polynomial_quotient(x**3 + 2*x + 1, x**2 - 1, x)
```
```text
= x
```

### Options

```python
polynomial_quotient(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)
```
```text
= 3 * x
```

### Scripts

```ws
polynomialQuotient(x^3 + 2 x + 1, x^2 - 1, x)
```
```text
x
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Related functions

[`polynomial_quotient_remainder`](polynomial_quotient_remainder.md) · [`polynomial_remainder`](polynomial_remainder.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
