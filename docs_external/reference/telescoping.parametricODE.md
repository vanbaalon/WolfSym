# telescoping.parametricODE

> `telescoping.parametricODE(f, x, a, b, t, assume=None, sample=None)`  
> the linear ODE Σ c_j F⁽ʲ⁾(t) = h(t) satisfied by F(t) = ∫_a^b f dx, or None.

*Module:* `wolfsymb.telescoping`

## Details

- Returns {"operator": [c_0, ..., c_r], "inhomogeneity": h(t), "certificate": G, "equation": an expression in y(t)}; h is the boundary term [G]_a^b. Useful when integrate cannot fix the constants of the ODE itself (the Legendre ODE of K(m) is returned this way).

## Examples

### Basic examples

```python
parametricODE(exp(-t*x**2), x, 0, oo, t)['equation']
```
```text
= diff[t](y(t)) + y(t) / (2 * t)
```

```python
parametricODE(exp(-x**2 + I*t*x), x, 0, oo, t)['equation']
```
```text
= t * y(t) / 2 + diff[t](y(t)) - 1/2 * I
```

### Options

```python
parametricODE(exp(-x - t**2/x)/sqrt(x), x, 0, oo, t, assume='t > 0', sample={t: 1})['equation']
```
```text
= diff[t, t](y(t)) - 4 * y(t)
```

### Properties and relations

```python
integrate(exp(-x**2)*cos(t*x), x, 0, oo)
```
```text
= sqrt(pi) * exp(-t^2 / 4) / 2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `assume` |  | `None` | region of the parameters (as for `integrate`), used for the boundary terms |
| `sample` |  | `None` | explicit sample values of the parameters inside the region (instead of those from assume) |

## Related functions

[`telescoping.creativeTelescoping`](telescoping.creativeTelescoping.md) · [`telescoping.holonomicODE`](telescoping.holonomicODE.md) · [`dsolve`](dsolve.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
