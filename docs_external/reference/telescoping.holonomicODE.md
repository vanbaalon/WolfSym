# telescoping.holonomicODE

> `telescoping.holonomicODE(f, x, a, b, t, assume=None)`  
> the ODE of F(t) = ∫_a^b f dx for a holonomic integrand, or None.

*Module:* `wolfsymb.telescoping`

## Details

- Returns {"operator", "inhomogeneity", "certificate", "equation"} as `telescoping.parametricODE`. integrate solves the ODE with `dsolve` and fixes its constants from values of the integral at a point or from limits there (Laurent coefficients of the basis must reproduce the value).

## Examples

### Basic examples

```python
holonomicODE(exp(-t*x)*besselJ(0, x), x, 0, oo, t)['equation']
```
```text
= t * y(t) / (t^2 + 1) + diff[t](y(t))
```

### Options

```python
holonomicODE(exp(-t*x)*besselJ(0, x), x, 0, oo, t, assume='t > 0')['equation']
```
```text
= t * y(t) / (t^2 + 1) + diff[t](y(t))
```

### Properties and relations

```python
integrate(exp(-a*x)*besselJ(0, b*x), x, 0, oo, assume='a > 0 && b > 0')
```
```text
= 1 / sqrt(a^2 + b^2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | region of the parameters, used for the boundary terms [Q]_a^b |

## Related functions

[`telescoping.holonomicTelescoping`](telescoping.holonomicTelescoping.md) · [`telescoping.parametricODE`](telescoping.parametricODE.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
