# hpl_algebra.sv_at_one

> `sv_at_one(word, convention='H', basis='mzv')`  
> the shuffle-regularised L_word(1) in single-valued MZVs (basis 'zetaSV' for zetaSV(...)).

*Module:* `wolfsymb.hpl_algebra`

## Details

- L(1) = Z(x0, x1) Z̃(x0, y1) with Z the regularised Drinfeld associator; weights 1, 2 and 4 vanish.

## Examples

### Basic examples

```python
sv_at_one([0, 0, 1])
```
```text
= 2 * zeta(3)
```

```python
sv_at_one([0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1], basis='zetaSV')
```
```text
= 2 * zetaSV(3)^2 * zetaSV(5) + 30 * zetaSV(11)
```

### Options

```python
sv_at_one([0, 0, 1], convention='G')
```
```text
= -2 * zeta(3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `convention` | str | `'H'` |  |
| `basis` | str | `'mzv'` |  |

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
