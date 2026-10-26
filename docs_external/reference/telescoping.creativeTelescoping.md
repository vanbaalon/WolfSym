# telescoping.creativeTelescoping

> `telescoping.creativeTelescoping(f, x, t, maxorder=3, maxdegree=8)`  
> (coefficients [c_0, ..., c_r], certificate G) with Σ c_j(t) D_tʲ f = D_x G for a hyperexponential f(x, t), or None.

*Module:* `wolfsymb.telescoping`

## Details

- f is hyperexponential in x and t (f_x/f and f_t/f rational: exponentials of rational functions times rational powers). The telescoper of smallest order is found by an ansatz and an exact linear solve over Q(t). Integrating Σ c_j D_tʲ f = D_x G over (a, b) gives an ODE for F(t) = ∫_a^b f dx (`telescoping.parametricODE`), which integrate solves with `dsolve`.
- cos(tx) is not hyperexponential: write it through exp(± I t x) (integrate does this itself).

## Examples

### Basic examples

```python
creativeTelescoping(exp(-t*x**2), x, t)
```
```text
= ([1 / (2 * t), 1], x * exp(-t * x^2) / (2 * t))
```

```python
creativeTelescoping(exp(-x**2 + I*t*x), x, t)
```
```text
= ([t / 2, 1], -1/2 * I * exp(I * t * x - x^2))
```

### Options

```python
creativeTelescoping(exp(-x - t**2/x)/sqrt(x), x, t, maxorder=2, maxdegree=4)
```
```text
= ([-4, 0, 1], 4 * exp(-t^2 / x - x) / sqrt(x))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxorder` | int | `3` | largest order r of the telescoper tried (default 3) |
| `maxdegree` | int | `8` | largest degree in x of the certificate ansatz (default 8) |

## Algorithms and credits

- G. Almkvist, D. Zeilberger, "The method of differentiating under the integral sign", J. Symbolic Comput. 10
  (1990) 571-591.

## Related functions

[`telescoping.parametricODE`](telescoping.parametricODE.md) · [`telescoping.holonomicTelescoping`](telescoping.holonomicTelescoping.md) · [`integrate`](integrate.md) · [`dsolve`](dsolve.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
