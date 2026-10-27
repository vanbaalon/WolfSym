# polynomial_quotient_remainder

> `polynomial_quotient_remainder(p, q, x)`  
> the pair (quotient, remainder) of the division of p by q in x.
>
> `polynomial_quotient_remainder(p, q, x, modulus=p)`  
> the division over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `PolynomialQuotient`, `PolynomialRemainder`.
- p = a·q + r with deg_x r < deg_x q. Other symbols are coefficients in the field of rational functions, so the leading coefficient of q in x is inverted (the result may have denominators).
- The coefficient arithmetic is exact: Fractions when all coefficients are numbers, canonical rational functions otherwise, integers mod p with `modulus`.

## Examples

### Basic examples

```python
polynomial_quotient_remainder(x**3 + 2*x + 1, x**2 - 1, x)
```
```text
= (x, 3 * x + 1)
```

### Scope

Symbolic coefficients:


```python
polynomial_quotient_remainder(a*x**3 + x, x**2 + b, x)
```
```text
= (a * x, x * (1 - a * b))
```

### Options

```python
polynomial_quotient_remainder(x**3 + 2*x + 1, 2*x**2 - 1, x, modulus=5)
```
```text
= (3 * x, 1)
```

### Properties and relations

```python
q, r = polynomial_quotient_remainder(x**4 + 1, x**2 + x + 1, x)
expand(q*(x**2 + x + 1) + r)
```
```text
= x^4 + 1
```

### Possible issues

```python
# raises: division by the zero polynomial
polynomial_quotient_remainder(x, 0, x)
```
```text
! ZeroDivisionError: polynomial division by zero
```

### Scripts

```ws
polynomialQuotientRemainder(x^3 + 2 x + 1, x^2 - 1, x)
```
```text
{x, 3 * x + 1}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Returns

(quotient, remainder), two Expr

## Errors

- `E_DOMAIN`: p or q is not a polynomial in x (negative or symbolic powers)

## Algorithms and credits

- Classical long division over the coefficient field. K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013).

## Related functions

[`polynomial_quotient`](polynomial_quotient.md) · [`polynomial_remainder`](polynomial_remainder.md) · [`polynomial_reduce`](polynomial_reduce.md) · [`polynomial_gcd`](polynomial_gcd.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
