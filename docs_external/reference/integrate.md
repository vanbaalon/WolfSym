# integrate

> `integrate(f, x)`  
> an antiderivative of f in x (no constant).
>
> `integrate(f, x, a, b)`  
> the definite integral from a to b (a, b may be -oo, oo).
>
> `integrate(f, x, a, b, assume="a > b > u > c")`  
> a definite integral with parameters, valid in the stated region.
>
> `integrate(f, x, a, b, backend="arb", digits=30)`  
> the numerical value as a certified `Ball`.

*Module:* `wolfsymb`

## Details

- Rules: powers and polynomials; rational functions by partial fractions (logarithms and arctangents); polynomials times exponentials, sines and cosines of linear arguments and their products (through exponentials, results written back with cos and sin); polynomials times logarithms (by parts); derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse (x = x(u) for a linear-fractional u).
- Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit is not decided); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly.
- The antiderivative is differentiated and compared with f before it is used; otherwise UnsupportedDomainError is raised.
- Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through `algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide.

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

### Options

```python
integrate(1/sqrt((3 - x)*(2 - x)*(x - 1)), x, 1, Fraction(3, 2))
```
```text
= 2 * carlsonRF(4, 3, 2)
```

```python
integrate(besselK(0, x), x, 0, oo, backend='arb', digits=20)
```
```text
= 1.5707963267948966192
```

```python
a, b, c, u = symbols('a b c u')
integrate(1/sqrt((a - x)*(b - x)*(x - c)), x, c, u, assume='a > b > u > c')
```
```text
= 2 * ellipticF(asin(sqrt(-(c - u) / (b - c))), (b - c) / (a - c)) / sqrt(a - c)
```

### Applications

```python
k = symbol('k')
integrate(1/sqrt(1 - k**2*sin(x)**2), x)
```
```text
= ellipticF(x, k^2)
```

```python
integrate(sqrt(x**2 + x + 1), x)
```
```text
= x * sqrt(x^2 + x + 1) / 2 + 3 * log(2 * x + 2 * sqrt(x^2 + x + 1) + 1) / 8 + sqrt(x^2 + x + 1) / 4
```

### Possible issues

no elementary antiderivative is found: raises UnsupportedDomainError integrate(exp(x**3), x)


### Scripts

```ws
integrate[x : 0 .. 1](x^2)
integrate(x exp(x), x)
integrate(1/(1 + x^2), x, 0, 1)
```
```text
1/3
exp(x) * (x - 1)
atan(1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `backend` | str | `'exact'` | backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb's integrator where possible, else a double-exponential estimate with certified=False). |
| `digits` | int | `30` | correct significant digits of numerical results |
| `assume` |  | `None` | Region of the parameters in which an elliptic or algebraic integral is evaluated, as a string of inequality chains such as 'a > b > u > c' or '0 < k < 1 && p > 0', or comparison expressions; with None (default) the result is piecewise(value, region, integral(...)) on the region of default sample values. |

## Returns

An expression. Without `assume`, a definite integral whose value depends on the region of its parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence condition is `piecewise(value, condition, divergent())`.

## Conventions

- elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m))
- principal branches; an antiderivative holds on the interval around the sample point it was built at (between singularities and branch points of the integrand)

## Errors

- `E_UNSUPPORTED_DOMAIN`: no antiderivative found, or a result that disagrees with the numerical integral
- `E_BUDGET_TIME`: a time budget ran out

## Related functions

[`dsolve`](dsolve.md) · [`diff`](diff.md) · [`limit`](limit.md) · [`integration.integrate_numeric`](integration.integrate_numeric.md) · [`elliptic.definite`](elliptic.definite.md)

## Guides

[Integration, differential equations and variational calculus](guide-derivations.md) · [Integration and elliptic integrals](guide-integration.md)
