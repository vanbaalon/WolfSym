# decompose

> `decompose(f, x)`  
> the complete functional decomposition [g1, ..., gk] with f = g1(g2(...gk(x))).

*Module:* `wolfsymb`

## Details

- Mathematica: `Decompose[f, x]`.
- Over Q, outermost component first; no component decomposes further, and every component but the first is monic with zero constant term (which makes each step unique for its degree). A polynomial that does not decompose (such as one of prime degree) gives `[f]`.
- Rational coefficients only.

## Examples

### Basic examples

```python
decompose(x**4 + x**2 + 1, x)
```
```text
= [x^2 + x + 1, x^2]
```

```python
decompose(x**6 + 3*x**4 + 3*x**2 + 1, x)
```
```text
= [x^3 + 3 * x^2 + 3 * x + 1, x^2]
```

### Scope

Three components:


```python
decompose(x**8 + 1, x)
```
```text
= [x^2 + 1, x^2, x^2]
```

Indecomposable:


```python
decompose(x**5 + x + 1, x)
```
```text
= [x^5 + x + 1]
```

### Properties and relations

```python
g, h = decompose(x**4 + 4*x**3 + 6*x**2 + 4*x + 3, x)
expand(substitute(g, {x: h}))
```
```text
= x^4 + 4 * x^3 + 6 * x^2 + 4 * x + 3
```

### Possible issues

```python
# raises: rational coefficients only
decompose(a*x**4 + 1, x)
```
```text
! UnsupportedDomainError: decompose: rational coefficients only
```

### Scripts

```ws
decompose(x^4 + x^2 + 1, x)
```
```text
{x^2 + x + 1, x^2}
```

## Errors

- `E_DOMAIN`: coefficients that are not rational numbers

## Algorithms and credits

- For each divisor d of the degree n, the inner polynomial is the polynomial part of the (n/d)-th root of f/lc(f) in Laurent series at infinity, and the outer one follows from the h-adic expansion of f; it fails when a remainder is not constant. D. Kozen, S. Landau, *Polynomial decomposition algorithms*, J. Symbolic Comput. 7 (1989), [doi:10.1016/S0747-7171(89)80027-6](https://doi.org/10.1016/S0747-7171(89)80027-6).

## Related functions

[`factor`](factor.md) · [`collect`](collect.md) · [`polynomial_quotient_remainder`](polynomial_quotient_remainder.md)

## Guides

[Polynomial toolkit: division, gcd, subresultants, square-free parts, decomposition, root isolation](guide-polytools.md)
