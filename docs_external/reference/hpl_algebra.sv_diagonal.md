# hpl_algebra.sv_diagonal

> `sv_diagonal(word, n, L=None, convention='H')`  
> Σ_p L^p [z^n z̄^n] of the expansion at 0 for n ≥ 1, as powers of 1/n times zSum(n − 1, …) (products of nested sums stuffled).

*Module:* `wolfsymb.hpl_algebra`

## Details

- [x^n] H(0^(m1−1) 1 … 0^(mk−1) 1; x) = n^(−m1) Z_{m2…mk}(n − 1): hpl_coefficient; zsum_generating and zsum_stuffle go the other way and multiply.

## Examples

### Basic examples

```python
sv_diagonal([0, 0, 1, 1], n, convention='G')
```
```text
= 1 / n^4
```

```python
hpl_coefficient([0, 1, 1], n)
```
```text
= zSum(n - 1, 1) / n^2
```

```python
zsum_stuffle(parse('zSum(n, 1)*zSum(n, 2)'))
```
```text
= zSum(n, 1, 2) + zSum(n, 2, 1) + zSum(n, 3)
```

### Options

```python
from wolfsymb import symbol
sv_diagonal([0, 1], symbol('n'), L=symbol('ell'))
```
```text
= 0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `L` |  | `None` |  |
| `convention` | str | `'H'` |  |

## Algorithms and credits

- Harmonic polylogarithms, shuffle algebra, values at 1 and argument transformations: E. Remiddi, J. A. M. Vermaseren,
  *Harmonic polylogarithms*, [arXiv:hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); T. Gehrmann, E. Remiddi,
  [arXiv:hep-ph/0107173](https://arxiv.org/abs/hep-ph/0107173) (numerical evaluation and transformations);
  D. Maître, *HPL, a Mathematica implementation*, [arXiv:hep-ph/0507152](https://arxiv.org/abs/hep-ph/0507152),
  [arXiv:hep-ph/0703052](https://arxiv.org/abs/hep-ph/0703052); J. Vollinga, S. Weinzierl, *GiNaC*,
  [arXiv:hep-ph/0410259](https://arxiv.org/abs/hep-ph/0410259); J. Ablinger, *HarmonicSums*,
  [arXiv:1011.1176](https://arxiv.org/abs/1011.1176); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Single-valued HPLs: F. Brown, *Single-valued multiple polylogarithms in one variable*, C. R. Acad. Sci. Paris
  338 (2004) 527; L. J. Dixon, C. Duhr, J. Pennington, *Single-valued harmonic polylogarithms and the multi-Regge
  limit*, [arXiv:1207.0186](https://arxiv.org/abs/1207.0186) (conventions and test values here); O. Schnetz,
  *Graphical functions and single-valued multiple polylogarithms*, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445)
  (*HyperlogProcedures*).

- Symmetries of the sphere with three punctures and conjugation of single-valued HPLs: F. Brown (2004, above);
  O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).
- Integration by parts with the Koba-Nielsen measure and the folded crossing maps: O. Schlotterer, S. Stieberger,
  [arXiv:1205.1516](https://arxiv.org/abs/1205.1516); F. Brown, C. Dupont,
  [arXiv:1810.07682](https://arxiv.org/abs/1810.07682); P. Vanhove, F. Zerbini,
  [arXiv:1812.03018](https://arxiv.org/abs/1812.03018).
- Nested sums Z_b(n): S. Moch, P. Uwer, S. Weinzierl, [arXiv:hep-ph/0110083](https://arxiv.org/abs/hep-ph/0110083).
- The analytic continuation of zeta(n + 2 eps, b): arXiv:2607.21139, App. D.

## Related functions

[`hpl_algebra.sv_series`](hpl_algebra.sv_series.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
