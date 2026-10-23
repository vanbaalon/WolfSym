# degree

> `degree(e, v)`  
> the degree of e in the symbol v (−1 for 0).

*Module:* `wolfsymb`

## Details

- Mathematica: `Exponent[e, v]` (which gives −∞ for 0).
- The expression is expanded first. Other symbols and atoms free of v are coefficients.
- A negative or non-integer power of v, or v inside an atom, raises `UnsupportedDomainError`.

## Examples

### Basic examples

```python
degree((x + 1)**5 + y, x)
```
```text
= 5
```

```python
degree(x**2*y**3, y)
```
```text
= 3
```

### Scope

```python
degree(sin(y)*x**3, x)
```
```text
= 3
```

```python
degree(0, x)
```
```text
= -1
```

### Possible issues

```python
# raises: not a polynomial in x
degree(x**2*sin(x), x)
```
```text
! UnsupportedDomainError: degree: the expression is not a polynomial in the variable
```

For negative powers, the exponents of coefficients(e, x):


```python
max(coefficients(x**2 + 1/x, x))
```
```text
= 2
```

## Related functions

[`coeff`](coeff.md) · [`coefficients`](coefficients.md) · [`poly_info`](poly_info.md) · [`PolyElement.degree`](PolyElement.degree.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
