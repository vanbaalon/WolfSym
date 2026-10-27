# factor_square_free

> `factor_square_free(f)`  
> f as a constant times pairwise coprime square-free factors raised to their multiplicities.
>
> `factor_square_free(f, as_list=True)`  
> the pair (constant, [(factor, multiplicity), ...]).
>
> `factor_square_free(f, modulus=p)`  
> over F_p.

*Module:* `wolfsymb`

## Details

- Mathematica: `FactorSquareFree[f]`.
- Factors with the same multiplicity are multiplied together, so the result has one factor per multiplicity, ascending: (x⁴ − 2x³ + x²) gives `(x^2 - x)^2`. The factors are primitive with positive leading coefficient. Multivariate polynomials and rational functions (negative multiplicities for the denominator) are supported.

## Examples

### Basic examples

```python
factor_square_free(x**5 + x**4 - x - 1)
```
```text
= (x^3 - x^2 + x - 1) * (x + 1)^2
```

```python
factor_square_free(x**4 - 2*x**3 + x**2)
```
```text
= (x^2 - x)^2
```

### Scope

```python
factor_square_free(expand((x*y + 1)**2*(x - y)**3))
```
```text
= (x * y + 1)^2 * (x - y)^3
```

```python
factor_square_free((x**2 - 1)**2/(x - 1)**3)
```
```text
= (x + 1)^2 / (x - 1)
```

### Options

```python
factor_square_free(x**5 + x**4 - x - 1, as_list=True)
```
```text
= (1, [(x^3 - x^2 + x - 1, 1), (x + 1, 2)])
```

```python
factor_square_free(x**4 + 2*x**2 + 1, modulus=3)
```
```text
= (x^2 + 1)^2
```

### Properties and relations

```python
f = expand((x - 1)**3*(x + 2)**2*(x**2 + 1))
expand(factor_square_free(f)) == f
```
```text
= True
```

### Scripts

```ws
factorSquareFree(x^5 + x^4 - x - 1)
```
```text
(x^3 - x^2 + x - 1) * (x + 1)^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` | int \| None | `None` | a prime p: compute over F_p (rational coefficients are reduced mod p) |
| `as_list` | bool | `False` | return (constant, [(factor, multiplicity)]) instead of a product |

## Algorithms and credits

- FLINT's `fmpq_mpoly_factor_squarefree` (Yun-type, FLINT, *Fast Library for Number Theory* (W. Hart, F. Johansson, D. Schultz and contributors), [flintlib.org](https://flintlib.org/doc/)); modulo p, the grouping of the irreducible factors of `factor`. K. O. Geddes, S. R. Czapor, G. Labahn, *Algorithms for Computer Algebra*, Kluwer (1992); J. von zur Gathen, J. Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge University Press (2013).

## Related functions

[`factor`](factor.md) · [`polynomial_gcd`](polynomial_gcd.md) · [`root_intervals`](root_intervals.md) · [`discriminant`](discriminant.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
