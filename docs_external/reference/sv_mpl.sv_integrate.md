# sv_mpl.sv_integrate

> `sv_integrate(expr, z, wrt='z', zbar=None)`  
> a single-valued primitive of Σ R(z, z̄) Π svmpl(z, w) in z, or in z̄ with wrt='zbar' (PolyLogTools' cGIntegrate).

*Module:* `wolfsymb.sv_mpl`

## Details

- In z the primitive follows that of G(w; z): partial fractions and integration by parts; in z̄ by conjugation. A pole at z = z̄ leads to a letter depending on z̄ and is not supported.

## Examples

### Basic examples

```python
sv_integrate(parse('svmpl(z, a)/(z - b)^2'), 'z')
```
```text
= svmpl(z, a) * (a - z) / (a * b - a * z - b^2 + b * z) - svmpl(z, b) / (a - b)
```

```python
sv_integrate(parse('svmpl(z, 1)/(conjugate(z) + 1)'), 'z', 'zbar')
```
```text
= 2 * log(2) * svmpl(z, -1) - 2 * log(2) * svmpl(z, 1) + svmpl(z, 1, -1)
```

### Options

```python
sv_integrate(parse('svmpl(z, 1)/(zb + 1)'), 'z', wrt='zbar', zbar='zb')
```
```text
= 2 * log(2) * svmpl(z, -1) - 2 * log(2) * svmpl(z, 1) + svmpl(z, 1, -1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `wrt` | str | `'z'` | A single-valued primitive of expr in z (wrt="z") or in zbar (wrt="zbar"): PolyLogTools' cGIntegrate. |
| `zbar` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_expand`](sv_mpl.sv_expand.md) · [`sv_mpl.sv_plane_integral`](sv_mpl.sv_plane_integral.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
