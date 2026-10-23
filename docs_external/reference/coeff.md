# coeff

> `coeff(e, m)`  
> the coefficient of the monomial m (coefficient 1) in the expanded form of e.
>
> `coeff(e, v, n)`  
> the coefficient of v^n for a generator v; n may be 0 or negative.

*Module:* `wolfsymb`

## Details

- Mathematica: `Coefficient[e, m]` and `Coefficient[e, v, n]`.
- A term matches when every base of m occurs in it with exactly the same exponent; the other factors of the term form the coefficient. Bases may be atoms (`sin(x)`, `1/(x + 1)`).
- The monomial must have coefficient 1, else `UnsupportedDomainError`.
- `coeff(e, v, n)` is `coefficients(e, v).get(n, 0)`: e must be a Laurent polynomial in v.

## Examples

### Basic examples

```python
coeff((x + y)**3, x**2*y)
```
```text
= 3
```

```python
coeff((x + y)**3, x**2)
```
```text
= 3 * y
```

### Scope

```python
coeff(x*y + x + x**2, x)
```
```text
= y + 1
```

```python
coeff(a*sin(x)**2 + b*sin(x), sin(x)**2)
```
```text
= a
```

```python
coeff(x/(x + 1), x)
```
```text
= 1 / (x + 1)
```

The term of degree 0 and a negative power:


```python
coeff(expand((x + a + 1/x)**2), x, 0)
```
```text
= a^2 + 2
```

```python
coeff(expand((x + a + 1/x)**2), x, -1)
```
```text
= 2 * a
```

### Possible issues

The monomial 1 matches every term, so it does not give the constant term:


```python
coeff(x**2 + 3, 1)
```
```text
= x^2 + 3
```

Use coeff(e, x, 0) for the term of degree 0 in x:


```python
coeff(x**2 + 3, x, 0)
```
```text
= 3
```

```python
# raises: the monomial must have coefficient 1
coeff(x**2 + 3*x, 2*x)
```
```text
! UnsupportedDomainError: coeff: the monomial must have coefficient 1
```

## Related functions

[`coefficients`](coefficients.md) · [`degree`](degree.md) · [`collect`](collect.md) · [`expand`](expand.md) · [`poly_info`](poly_info.md)

## Guides

[Polynomials, rational functions, linear systems and code generation](guide-polynomials.md)
