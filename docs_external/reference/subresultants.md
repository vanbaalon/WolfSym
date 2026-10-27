# subresultants

> `subresultants(f, g, x)`  
> the principal subresultant coefficients [psc_0, ..., psc_(n-1)], n = min(deg f, deg g); psc_0 is the resultant.
>
> `subresultants(f, g, x, polynomials=True)`  
> the subresultant polynomials S_0, ..., S_(n-1).
>
> `subresultants(f, g, x, modulus=p)`  
> over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `Subresultants[f, g, x]` (principal subresultant coefficients).
- S_j is the determinant polynomial of the Sylvester submatrix with m+n−2j rows (rows of f first) and psc_j its coefficient of x^j; deg S_j ≤ j. psc_0 equals `resultant(f, g, x)`, with the same sign.
- Gcd criterion: if h = gcd(f, g) has degree d, then psc_j = 0 for j < d and psc_d ≠ 0; S_d is a multiple of h.
- Other symbols are coefficients (the determinants are computed in the field of rational functions).

## Examples

### Basic examples

```python
subresultants(x**3 + x + 1, x**2 - 2, x)
```
```text
= [-17, 3]
```

```python
resultant(x**3 + x + 1, x**2 - 2, x)
```
```text
= -17
```

### Scope

```python
subresultants(x**3 + a*x + 1, x**2 - b, x)
```
```text
= [1 - a^2 * b - 2 * a * b^2 - b^3, a + b]
```

### Options

```python
subresultants(x**3 + x + 1, x**2 - 2, x, polynomials=True)
```
```text
= [-17, 3 * x + 1]
```

```python
subresultants(x**3 + x + 1, x**2 - 2, x, modulus=7)
```
```text
= [4, 3]
```

### Properties and relations

A common factor of degree 1 zeroes the first coefficient:


```python
subresultants(expand((x - 1)*(x + 2)), expand((x - 1)*(x - 5)), x)
```
```text
= [0, -7]
```

### Scripts

```ws
subresultants(x^3 + x + 1, x^2 - 2, x)
```
```text
{-17, 3}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `polynomials` | bool | `False` | return the subresultant polynomials instead of their principal coefficients |
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |

## Algorithms and credits

- Determinants of Sylvester-Habicht submatrices by Gaussian elimination over the coefficient field. K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013).

## Related functions

[`resultant`](resultant.md) · [`discriminant`](discriminant.md) · [`polynomial_gcd`](polynomial_gcd.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
