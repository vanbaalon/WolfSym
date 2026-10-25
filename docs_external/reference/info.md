# info

> `info(name)`  
> the help entry of a function as an object: `.usage`, `.options`, `.examples`, `.to_json()`; it renders as the full page in notebooks.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
e = info('integrate')
e.summary
```
```text
= Antiderivative or definite integral of f in x, every result checked.
```

```python
sorted(info('series').options)
```
```text
= ['order', 'point', 'side', 'terms']
```

```python
info('besselY').name  # documented with besselJ
```
```text
= besselJ
```

### Scripts

```ws
info("integrate")
```
```text
# integrate

`integrate(f, x)`  
an antiderivative of f in x (no constant).

`integrate(f, x, a, b)`  
the definite integral from a to b (a, b may be -oo, oo).

`integrate(f, x, a, b, assume="a > b > u > c")`  
a definite integral with parameters, valid in the stated region.

`integrate(f, x, a, b, backend="arb", digits=30)`  
the numerical value as a certified `Ball`.

## Details

- Rules: powers and polynomials; rational functions by partial fractions (logarithms and arctangents); polynomials times exponentials, sines and cosines of linear arguments and their products (through exponentials, results written back with cos and sin); polynomials times logarithms (by parts); derivatives of unknown functions; the substitution rule, forwards (f(u) u') and inverse (x = x(u) for a linear-fractional u).
- Definite integrals use the antiderivative and limits at the endpoints (termwise when the whole limit is not decided); Gaussian moments P(x) exp(-c x^2) over (-oo, oo) or (0, oo) are evaluated directly.
- The antiderivative is differentiated and compared with f before it is used; otherwise UnsupportedDomainError is raised.
- Algebraic integrands R(x, √P), deg P ≤ 4, and algebraic functions of sin and cos go through `algint` (elliptic integrals in Legendre form: ∫dx/√(1 − k² sin²x) = F(x|k²)); definite integrals of R(x)/√(cubic or quartic) through Carlson's reduction (`elliptic.definite`); see the integration guide.

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | Region of the parameters in which an elliptic or algebraic integral is evaluated, as a string of inequality chains such as 'a > b > u > c' or '0 < k < 1 && p > 0', or comparison expressions; with None (default) the result is piecewise(value, region, integral(...)) on the region of default sample values. |
| `backend` | str | `'exact'` | backend="arb": the numerical integral as a Ball (wolfsymb.integration.integrate_numeric: certified by Arb's integrator where possible, else a double-exponential estimate with certified=False). |
| `digits` | int | `30` | correct significant digits of numerical results |

## Returns

An expression. Without `assume`, a definite integral whose value depends on the region of its parameters is `piecewise(value, region, integral(f, x, a, b))`; a result valid under a convergence condition is `piecewise(value, condition, divergent())`.

## Conventions

- elliptic integrals in Mathematica's parameter m = k^2 (ellipticF(phi, m))
- principal branches; an antiderivative holds on the interval around the sample point it was built at (between singularities and branch points of the integrand)

## Errors

- `E_BUDGET_TIME`: a time budget ran out
- `E_UNSUPPORTED_DOMAIN`: no antiderivative found, or a result that disagrees with the numerical integral

## Related

`dsolve` · `diff` · `limit` · `integration.integrate_numeric` · `elliptic.definite`
```

## Related functions

[`help`](help.md) · [`options`](options.md)

## Guides

[Expressions, syntax and contexts](guide-core.md)
