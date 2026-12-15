# hpl_algebra.kn_shift

> `kn_shift(f, z, s, t, kind='z', convention='H')`  
> integration by parts with the Koba–Nielsen measure |z|^(2s−2)|1 − z|^(2t−2) d²z: an integrand g in svhpl(z, ·) with ∫ |z|² f = ∫ g (kind 'z') or ∫ |1 − z|² f = ∫ g ('1-z'); kn_crossing gives the folded crossing maps, kn_symmetrize the z ↔ z̄ projection.

*Module:* `wolfsymb.hpl_algebra`

## Details

- On generating series z L ≃ A^(−1)(s + x0) L and z̄ L ≃ L (s + x0) B^(−1), with A = s + t + x0 − x1 and B = s + t + x0 − y1 (∂_z̄ L = L (x0/z̄ + y1/(1 − z̄))); (1 − z) L ≃ A^(−1)(t − x1) L, (1 − z̄) L ≃ L (t − y1) B^(−1).
- kn_crossing(f, z, s, t, kind): with A(s, t) = ∫ f, an integrand for the same measure giving A(t, s) ('st', z → 1 − z), A(u, t) ('su', z → 1/z with the |z|² shift) or A(s, u) ('tu', z → z/(z − 1) with the |1 − z|² shift), u = −s − t.
- Checked against derivatives of the complex beta function through weight 2.

## Examples

### Basic examples

```python
kn_shift(parse('1'), z, s, t)
```
```text
= s^2 / (s^2 + 2 * s * t + t^2)
```

```python
kn_shift(parse('svhpl(z, 0)'), z, s, t)
```
```text
= s^2 * svhpl(z, 0) / (s^2 + 2 * s * t + t^2) + 2 * s * t / (s^3 + 3 * s^2 * t + 3 * s * t^2 + t^3)
```

```python
kn_crossing(parse('svhpl(z, 0)'), z, s, t, 'su')
```
```text
= -s^2 * svhpl(z, 0) / (s^2 + 2 * s * t + t^2) - 2 * s * t / (s^3 + 3 * s^2 * t + 3 * s * t^2 + t^3)
```

### Options

```python
kn_shift(parse('svhpl(z, 1)'), z, *symbols('s t'), kind='1-z')
```
```text
= t^2 * svhpl(z, 1) / (s^2 + 2 * s * t + t^2) - 2 * s * t / (s^3 + 3 * s^2 * t + 3 * s * t^2 + t^3)
```

```python
kn_shift(parse('svmpl(z, 1)'), z, *symbols('s t'), convention='G')
```
```text
= s^2 * svmpl(z, 1) / (s^2 + 2 * s * t + t^2) - 2 * s^2 / (s^3 + 3 * s^2 * t + 3 * s * t^2 + t^3)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `kind` | str | `'z'` |  |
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

[`hpl_algebra.sv_transform`](hpl_algebra.sv_transform.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
