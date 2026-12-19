# sv_mpl.sv_weight

> `sv_weight(expr)`  
> {weight: part}: expand(expr) by transcendental weight.

*Module:* `wolfsymb.sv_mpl`

## Details

- The length of the words of svmpl, svhpl, mpl, hpl; log and π 1; ζ(n) and polyLog(n, x) n; mzv the sum of its indices; symbols and rational functions 0.

## Examples

### Basic examples

```python
sv_weight(parse('s*svmpl(z,0,1)*zeta(3) + t*svmpl(z,1)^2 + pi^2'))
```
```text
= {2: t * svmpl(z, 1)^2 + pi^2, 5: s * svmpl(z, 0, 1) * zeta(3)}
```

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_product`](sv_mpl.sv_product.md)

## Guides

[Perturbative world-sheet saddles](guide-worldsheet-saddle.md) · [Multiloop Feynman integrals](guide-multiloop.md)
