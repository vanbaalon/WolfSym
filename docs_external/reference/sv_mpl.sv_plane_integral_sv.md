# sv_mpl.sv_plane_integral_sv

> `sv_plane_integral_sv(expr, u, z, ubar=None, zbar=None, regularization=None, coefficients=False, log_radii=None)`  
> ∫_ℂ d²u/π expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z.

*Module:* `wolfsymb.sv_mpl`

## Details

- sv_plane_integral in u, followed by sv_fibration in z; the options are those of sv_plane_integral.

## Examples

### Basic examples

```python
sv_plane_integral_sv(parse('(svmpl(z,0)+svmpl(u,z)-svmpl(u,0))*svmpl(u,0)/((u-1)*conjugate(u))'), 'u', 'z')
```
```text
= svmpl(z, 1, 0, 0)
```

### Options

```python
sv_plane_integral_sv(parse('svmpl(u,z)/(u*conjugate(u))'), 'u', 'z', regularization='LogCutoff', coefficients=True)
```
```text
= [svmpl(z, 0, 0), 2 * svmpl(z, 0), 2]
```

```python
sv_plane_integral_sv(parse('zb*svmpl(u,0)*svmpl(u,z)/((u-1)*ub*u)'), 'u', 'z', ubar='ub', zbar='zb', regularization='LogCutoff')
```
```text
= zb * svmpl(z, 1, 0, 0) - zb * svmpl(z, 0, 0, 0)
```

```python
sv_plane_integral_sv(parse('1/((u-z)*(conjugate(u)-conjugate(z)))'), 'u', 'z', regularization='LogCutoff', log_radii={'z': 'svmpl(z,0)+svmpl(z,1)'})
```
```text
= -svmpl(z, 0) - svmpl(z, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `ubar` |  | `None` |  |
| `zbar` |  | `None` |  |
| `regularization` |  | `None` |  |
| `coefficients` |  | `False` |  |
| `log_radii` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_plane_integral`](sv_mpl.sv_plane_integral.md) · [`sv_mpl.sv_fibration`](sv_mpl.sv_fibration.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
