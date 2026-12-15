# hpl_algebra.sv_series

> `sv_series(word, z, point='0', L=None, convention='H')`  
> the expansion of L_word(z) at 0 (Σ L^p c H(u; z) H(v; z̄), L = log|z|², u and v without trailing zeros), at 1 (in H(1 − z), L = log|1 − z|²) or at 'inf' (in H(1/z), L = −log|z|²); sv_expansion_at_zero gives [(p, u, v, c)].

*Module:* `wolfsymb.hpl_algebra`

## Details

- L(z) = L_X^reg(z) e^(x0 L) L̃_Y^reg(z̄); the log z̄ powers recombine with log z into L, so the coefficient of L^p is read from the terms without log z̄. At 1 and ∞ the maps 1 − z and 1/z are applied first.

## Examples

### Basic examples

```python
sv_series([0, 1], z)
```
```text
= hpl(z, 0, 1) - L * log(1 - conjugate(z)) - hpl(conjugate(z), 0, 1)
```

```python
sv_series([0, 1], z, '1')
```
```text
= hpl(1 - conjugate(z), 0, 1) - L * log(z) - hpl(1 - z, 0, 1)
```

### Options

```python
sv_series([0, 1], z, point='1', L=parse('ell'), zbar=parse('zb'), convention='G')
```
```text
= ell * log(z) + hpl(1 - z, 0, 1) - hpl(1 - zb, 0, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `point` |  | `'0'` | the expansion point |
| `L` |  | `None` |  |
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

[`hpl_algebra.sv_diagonal`](hpl_algebra.sv_diagonal.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
