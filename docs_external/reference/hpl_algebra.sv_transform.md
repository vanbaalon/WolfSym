# hpl_algebra.sv_transform

> `sv_transform(word, z, kind, convention='H')`  
> L_word(φ(z)) as Σ c svhpl(z, v) for kind '1-z', '1/z', 'z/(z-1)', '1-1/z', '1/(1-z)' or 'conj' (z → z̄); sv_transform_table gives {v: c}, sv_rewrite rewrites heads of these arguments.

*Module:* `wolfsymb.hpl_algebra`

## Details

- Recursive on the first letter (∂_z L_{aw}(φ) is a combination of 1/z, 1/(1 − z) times L_w(φ)); the constant is fixed by the regularised L_w(1) at z = 0 for 1 − z and at z = 1 for 1/z; z/(z − 1) needs none. Conjugation is read off from the antiholomorphic part; it is an involution at every weight and differs from word reversal from weight 4 (ζ terms).
- The tables up to weight 9 (1022 words) take well under a second; they compose to the S3 group relations.

## Examples

### Basic examples

```python
sv_transform([0, 0, 1, 1], z, 'conj')
```
```text
= svhpl(z, 1, 1, 0, 0) - 2 * svhpl(z, 1) * zeta(3)
```

```python
sv_transform([0, 1], z, '1/z')
```
```text
= -svhpl(z, 0, 0) - svhpl(z, 0, 1)
```

```python
sv_transform_table([1, 0, 1, 1], 'conj', 'G')
```
```text
= {(1,): 6 * zeta(3), (1, 1, 0, 1): 1}
```

### Options

```python
sv_transform([0, 1], z, '1-z', convention='G')
```
```text
= svmpl(z, 1, 0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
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

[`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md) · [`hpl_algebra.sv_at_one`](hpl_algebra.sv_at_one.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
