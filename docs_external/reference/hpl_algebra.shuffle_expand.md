# hpl_algebra.shuffle_expand

> `shuffle_expand(expr)`  
> products of HPLs with the same argument written as sums of HPLs: H(u; x) H(v; x) = Σ_(w ∈ u ш v) H(w; x).

*Module:* `wolfsymb.hpl_algebra`

## Details

- Weight-1 HPLs evaluate to logarithms on construction; log x, log(1 − x) and log(1 + x) are read as H(0), −H(1) and H(−1) when they multiply an HPL of the same argument.

## Examples

### Basic examples

```python
shuffle_expand(parse('hpl(x, 0)*hpl(x, 0, 1)'))
```
```text
= 2 * hpl(x, 0, 0, 1) + hpl(x, 0, 1, 0)
```

```python
shuffle_expand(parse('hpl(x, 1, 0)^2'))
```
```text
= 2 * hpl(x, 1, 0, 1, 0) + 4 * hpl(x, 1, 1, 0, 0)
```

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

## Related functions

[`hpl_algebra.at_one`](hpl_algebra.at_one.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
