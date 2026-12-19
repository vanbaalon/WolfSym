# sv_mpl.sv_plane_integral

> `sv_plane_integral(expr, z, zbar=None)`  
> ∫_ℂ d²z/π expr, d²z = dRe z dIm z.
>
> `sv_plane_integral(expr, z, regularization='LogCutoff', coefficients=False)`  
> the finite part of the integral over |z − a| > ε, |z| < 1/ε; with coefficients=True the list of the coefficients of log(ε)^q, q = 0, 1, …, summed over all points; with coefficients='points' those of log(ε_a)^q, q = 1, 2, …, for each point a.
>
> `sv_plane_integral(expr, z, regularization='LogCutoff', log_radii={a: κ_a, …})`  
> the same with the radius ε r_a at the point a, κ_a = log r_a² (a = 'oo': |z| < 1/(ε r)).

*Module:* `wolfsymb.sv_mpl`

## Details

- With F a single-valued primitive, ∂_z F = expr, the integral is the coefficient of 1/z̄ of F at infinity minus the sum of the coefficients of 1/(z̄ − ā) at the singular points a.
- Convergence is checked on the expansions at every singular point and at infinity (E_DIVERGENT).
- LogCutoff cuts out the disc |z − a| < ε at 0 and at every singular point a, and |z| > 1/ε; powers of log ε are dropped or returned as coefficients, divergences like powers of 1/ε are still refused.
- The coefficients multiply log ε, ε the radius, not log ε²: ∫ d²z/(π|z|²) gives [0, −4], −2 from 0 and −2 from infinity.

## Examples

### Basic examples

```python
sv_plane_integral(parse('svmpl(z,0)*svmpl(z,1)/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z')
```
```text
= 4 * zeta(3)
```

```python
sv_plane_integral(parse('svmpl(z,0)^2/((z^2-1)*(conjugate(z)^2-1))'), 'z')
```
```text
= 7 * zeta(3) / 2
```

### Options

```python
sv_plane_integral(parse('svmpl(z,0)*svmpl(z,1)/(z*zb*(z-1)*(zb-1))'), 'z', zbar='zb')
```
```text
= 4 * zeta(3)
```

```python
sv_plane_integral(parse('1/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z', regularization='LogCutoff', coefficients=True)
```
```text
= [0, -4]
```

```python
sv_plane_integral(parse('1/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z', regularization='LogCutoff', coefficients='points')
```
```text
= {0: [-2], 1: [-2], 'oo': [0]}
```

```python
sv_plane_integral(parse('1/(z*conjugate(z))'), 'z', regularization='LogCutoff', log_radii={0: 'k0', 'oo': 'k'})
```
```text
= -k - k0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `zbar` |  | `None` |  |
| `regularization` |  | `None` | regularization="LogCutoff": the integral over \|z - a\| > eps (a = 0 and the singular points), \|z\| < 1/eps, without the powers of log(eps); divergences like powers of 1/eps still raise E_DIVERGENT. coefficients=True: the list [finite part, coefficient of log(eps), of log(eps)^2, ...], eps the radius (not eps^2), summed over all points. |
| `coefficients` |  | `False` | regularization="LogCutoff": the integral over \|z - a\| > eps (a = 0 and the singular points), \|z\| < 1/eps, without the powers of log(eps); divergences like powers of 1/eps still raise E_DIVERGENT. coefficients=True: the list [finite part, coefficient of log(eps), of log(eps)^2, ...], eps the radius (not eps^2), summed over all points. |
| `log_radii` |  | `None` | coefficients="points": {a: [coefficient of log(eps_a), of log(eps_a)^2, ...]} for 0, every singular point and "oo", eps_a the radius at a alone. log_radii={a: log(r_a^2)}: the radius at a is eps r_a (a = "oo": \|z\| < 1/(eps r)), r = 1 at the points left out. |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

- Cutoff at the punctures: P. Vanhove, F. Zerbini, [arXiv:1812.03018](https://arxiv.org/abs/1812.03018).

## Related functions

[`sv_mpl.sv_integrate`](sv_mpl.sv_integrate.md) · [`sv_mpl.sv_plane_integral_sv`](sv_mpl.sv_plane_integral_sv.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
