# telescoping.holonomicTelescoping

> `telescoping.holonomicTelescoping(f, x, t, maxorder=3, maxdegree=6)`  
> (coefficients [c_0, ..., c_r], certificate Q) with Σ c_j D_tʲ f = D_x Q for a holonomic f(x, t), or None.

*Module:* `wolfsymb.telescoping`

## Details

- The integrand is the first component of a vector with a Pfaffian system (`telescoping.holonomicSystem`). A telescoper Σ c_j(t) D_tʲ and a certificate Q = q·F with Σ c_j v_j = ∂ₓq + q A (v_j the coordinates of D_tʲ f) are found by exact linear algebra over Q(t, parameters), of the smallest order found.
- Used by `integrate` for G&R 6.61x-type integrals: ∫₀^∞ e^(−ax) J₀(bx) dx = 1/√(a² + b²), ∫₀^∞ e^(−ax²) J₀(bx) dx = √π e^(−b²/8a) I₀(b²/8a)/(2√a), ∫₀^∞ e^(−ax) J₀(bx)² dx = 2K(−4b²/a²)/(πa).

## Examples

### Basic examples

```python
holonomicTelescoping(exp(-t*x)*besselJ(0, x), x, t)[0]
```
```text
= [t / (t^2 + 1), 1]
```

### Options

```python
holonomicTelescoping(exp(-t*x)*besselJ(0, x), x, t, maxorder=2, maxdegree=4)[0]
```
```text
= [t / (t^2 + 1), 1]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `maxorder` | int | `3` | largest order r of the telescoper tried (default 3) |
| `maxdegree` | int | `6` | largest degree of the certificate ansatz in x (default 6) |

## Algorithms and credits

- F. Chyzak, "An extension of Zeilberger's fast algorithm to general holonomic functions", Discrete Math. 217
  (2000) 115-134.
- C. Koutschan, "A fast approach to creative telescoping", Math. Comput. Sci. 4 (2010) 259-266.

## Related functions

[`telescoping.holonomicSystem`](telescoping.holonomicSystem.md) · [`telescoping.holonomicODE`](telescoping.holonomicODE.md) · [`telescoping.creativeTelescoping`](telescoping.creativeTelescoping.md) · [`integrate`](integrate.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
