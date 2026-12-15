# sv_mpl.sv_plane_integral

> `sv_plane_integral(expr, z, zbar=None)`  
> ∫_ℂ d²z/π expr, d²z = dRe z dIm z.

*Module:* `wolfsymb.sv_mpl`

## Details

- With F a single-valued primitive, ∂_z F = expr, the integral is the coefficient of 1/z̄ of F at infinity minus the sum of the coefficients of 1/(z̄ − ā) at the singular points a.
- Convergence is checked on the expansions at every singular point and at infinity (E_DIVERGENT).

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

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `zbar` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_integrate`](sv_mpl.sv_integrate.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
