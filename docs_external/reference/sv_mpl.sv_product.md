# sv_mpl.sv_product

> `sv_product(a, b, …)`  
> the shuffle-reduced product of linear combinations of svmpl with arbitrary coefficients, collected in svmpl(z, w).

*Module:* `wolfsymb.sv_mpl`

## Details

- Sums are distributed in the kernel, every distinct product of functions is shuffled once and everything else is an opaque coefficient.

## Examples

### Basic examples

```python
sv_product('c1*svmpl(z,0) + c2*svmpl(z,1)', 'c3*svmpl(z,0) + c4')
```
```text
= 2 * c1 * c3 * svmpl(z, 0, 0) + c1 * c4 * svmpl(z, 0) + c2 * c3 * svmpl(z, 0, 1) + c2 * c3 * svmpl(z, 1, 0) + c2 * c4 * svmpl(z, 1)
```

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_expand`](sv_mpl.sv_expand.md) · [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md)

## Guides

[Perturbative world-sheet saddles](guide-worldsheet-saddle.md) · [Multiloop Feynman integrals](guide-multiloop.md)
