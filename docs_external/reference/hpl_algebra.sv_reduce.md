# hpl_algebra.sv_reduce

> `sv_reduce(expr, z, convention='H', zbar=None)`  
> a single-valued combination of HPLs of z and z̄ (and of svhpl/svmpl heads of z, 1 − z, 1/z, … and their conjugates) as Σ c svhpl(z, w), read off from its holomorphic part.

*Module:* `wolfsymb.hpl_algebra`

## Details

- The holomorphic part (the H(u; z) H(; z̄) terms) of L_w is exactly H(w; z), so the coefficients are read from it; the rest must then match, otherwise E_NOT_SINGLE_VALUED.
- convention 'G' writes svmpl(z, w) = (−1)^#1(w) svhpl(z, w) (∂_z svmpl(z, 1, w) = svmpl(z, w)/(z − 1)); sv_coefficients gives the table, is_single_valued the test, sv_shuffle products.

## Examples

### Basic examples

```python
sv_reduce(parse('svhpl(z, 0, 1)*svhpl(z, 1)'), z)
```
```text
= 2 * svhpl(z, 0, 1, 1) + svhpl(z, 1, 0, 1)
```

```python
sv_reduce(svhpl([0, 0, 1, 1], z), z, 'G')
```
```text
= svmpl(z, 0, 0, 1, 1)
```

```python
is_single_valued(parse('hpl(z, 0, 1)'), z)
```
```text
= False
```

### Options

```python
sv_reduce(parse('hpl(z, 1) + hpl(zb, 1)'), z, zbar=parse('zb'), convention='G')
```
```text
= -svmpl(z, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `convention` | str | `'H'` |  |
| `zbar` |  | `None` |  |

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

[`hpl_algebra.sv_transform`](hpl_algebra.sv_transform.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
