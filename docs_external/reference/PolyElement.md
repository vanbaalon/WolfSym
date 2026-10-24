# PolyElement

> `PolyElement`  
> an element of a `PolynomialRing`: an expanded polynomial with ring-checked arithmetic.

*Module:* `wolfsymb`

## Details

- Supports `+`, `-`, `*` with elements of the same ring, Python ints and `Fraction`s, `**` with a non-negative integer exponent, unary `-`, `==`, hashing and `len` (number of terms). Elements are native FLINT `fmpq_mpoly` polynomials: arithmetic never builds expressions, and `to_expr()` converts on request (cached).
- Elements of different rings do not mix (`UnsupportedDomainError`); mixing with a plain `Expr` is a `TypeError` (convert with `R(expr)` or `p.to_expr()`).
- Attributes: `ring`, `expr`. There is no division; use `together`/`gcd_poly`/`factor` on `p.to_expr()`.

## Examples

### Basic examples

```python
(u + v)**2 - 2*u*v
```
```text
= u^2 + v^2
```

```python
Fraction(1, 2)*u - 3
```
```text
= u / 2 - 3
```

### Properties and relations

```python
(u + v) == R(u.to_expr() + v.to_expr())
```
```text
= True
```

```python
factor(((u + v)**3).to_expr())
```
```text
= (u + v)^3
```

### Possible issues

```python
# raises: different rings
S, (w,) = polynomial_ring('w')
u + w
```
```text
! UnsupportedDomainError: elements of different polynomial rings
```

```python
# raises: negative powers leave the ring
u**-1
```
```text
! UnsupportedDomainError: polynomial powers need a non-negative integer exponent
```

## Related functions

[`PolynomialRing`](PolynomialRing.md) · [`PolyElement.degree`](PolyElement.degree.md) · [`PolyElement.to_expr`](PolyElement.to_expr.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
