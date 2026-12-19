# sv_mpl.sv_log

> `sv_log(u, a)`  
> log|u − a|² = svmpl(u, a) + svmpl(a, 0), as a function of u with the letter a.

*Module:* `wolfsymb.sv_mpl`

## Details

- svmpl(u, a) alone is log|1 − u/a|²: sums over punctures Σ p_i log|u − z_i|² need the constant log|z_i|².

## Examples

### Basic examples

```python
sv_log('u', 'z')
```
```text
= svmpl(u, z) + svmpl(z, 0)
```

```python
sv_dz(sv_log('u', 'z'), 'u')
```
```text
= 1 / (u - z)
```

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_plane_integral`](sv_mpl.sv_plane_integral.md) · [`sv_mpl.sv_expand`](sv_mpl.sv_expand.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
