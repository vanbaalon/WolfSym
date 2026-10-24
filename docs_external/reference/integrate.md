# integrate

> `integrate(f, x)`  
> an antiderivative of f in x (no constant).
>
> `integrate(f, x, a, b)`  
> the definite integral from a to b (a, b may be -oo, oo).

*Module:* `wolfsymb`

## Details

- Rules: powers and polynomials; rational functions by partial fractions (logarithms and arctangents); polynomials times exponentials, sines and cosines of linear arguments and their products (through exponentials, results written back with cos and sin); polynomials times logarithms (by parts); derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse (x = x(u) for a linear-fractional u).
- Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit is not decided); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly.
- The antiderivative is differentiated and compared with f before it is used; otherwise UnsupportedDomainError is raised.

## Examples

### Basic examples

```python
integrate(x * sin(3*x), x)
```
```text
= sin(3 * x) / 9 - x * cos(3 * x) / 3
```

```python
integrate((2*x + 3)/(x**2 + 2*x + 5), x)
```
```text
= atan((x + 1) / 2) / 2 + log(x * (x + 2) + 5)
```

```python
integrate(x**2 * exp(-x), x, 0, oo)
```
```text
= 2
```

### Scope

```python
integrate(sin(x)**2 * cos(x)**3, x)
```
```text
= sin(x) / 8 - sin(3 * x) / 48 - sin(5 * x) / 80
```

```python
integrate(exp(-x) * cos(x), x)
```
```text
= -exp(-x) * (cos(x) - sin(x)) / 2
```

```python
integrate(diff(A(r), r) / A(r), r)
```
```text
= log(A(r))
```

```python
integrate(x**2 * exp(-a*x**2), x, -oo, oo)
```
```text
= sqrt(pi) / (2 * a^(3/2))
```

### Possible issues

no elementary antiderivative is found: raises UnsupportedDomainError integrate(exp(x**3), x)


## Related functions

[`dsolve`](dsolve.md) · [`diff`](diff.md) · [`limit`](limit.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md)
