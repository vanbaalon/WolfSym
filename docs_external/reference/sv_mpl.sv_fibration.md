# sv_mpl.sv_fibration

> `sv_fibration(expr, z, zbar=None)`  
> every svmpl(x, a1, …, an) with x and the letters rational in z, such as svmpl(1, 0, 1, z/(z − 1)), in svmpl(z, w) with letters free of z.

*Module:* `wolfsymb.sv_mpl`

## Details

- The total differential of G(a1, …, an; x) holds for the single-valued functions with ∂_z, and is integrated in z; the constant is the limit z → 0 with log|z|² → 0, a product of single-valued values at 1 and infinity after the path is cut at the scales z^k of the letters.
- The differences of the letters, x and 0 must factor into linear polynomials in z; a letter may not depend on z and z̄ together.

## Examples

### Basic examples

```python
sv_fibration(parse('svmpl(1,0,1,z/(z-1)) - svmpl(1,z/(z-1),1,1) - 2*zeta(3)'), 'z')
```
```text
= svmpl(z, 1, 0, 0)
```

```python
sv_fibration(parse('svmpl(1, z, a, 0)'), 'z')
```
```text
= svmpl(1, 0, a) * svmpl(z, a) - svmpl(1, 0, a) * svmpl(z, 1) - 2 * svmpl(1, 0, 0, a) - svmpl(z, a, 0, 0) + svmpl(z, a, 0, 1)
```

### Options

```python
sv_fibration(parse('zb*svmpl(1, z, 1)'), 'z', zbar='zb')
```
```text
= zb * svmpl(z, 1, 1) - zb * svmpl(z, 1, 0)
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

- Differential and boundary values follow the holomorphic fibration basis: E. Panzer, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).

## Related functions

[`sv_mpl.sv_plane_integral_sv`](sv_mpl.sv_plane_integral_sv.md) · [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
