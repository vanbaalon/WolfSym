# hpl_algebra.zeta_reg

> `zeta_reg(n, b, eps)`  
> ζ(n + 2ε, b1, …, bk) = Σ_(m1 > m2 > …) m1^(−n−2ε) m2^(−b1) … continued to n ≤ 1, as a Laurent polynomial in ε through ε^0 (EulerGamma kept).

*Module:* `wolfsymb.hpl_algebra`

## Details

- n ≥ 2: the MZV; n = 1: (D.14)–(D.15), the leading ones of b split off with shuffle-regularised values and Γ(1 + 2ε)^(−1)(2ε)^(−i) factors; n ≤ 0: the Euler–Maclaurin recursion (D.12) with Bernoulli numbers.

## Examples

### Basic examples

```python
zeta_reg(1, [2], eps)
```
```text
= pi^2 * EulerGamma / 6 + pi^2 / (12 * eps) - 2 * zeta(3)
```

```python
zeta_reg(0, [2], eps)
```
```text
= -pi^2 / 12 - EulerGamma - 1 / (2 * eps) - 1
```

```python
zeta_reg(1, [1, 2], eps)
```
```text
= 7 * pi^4 / 360 + pi^2 * EulerGamma^2 / 12 - 2 * EulerGamma * zeta(3) + pi^2 / (24 * eps^2) + (pi^2 * EulerGamma / 12 - zeta(3)) / eps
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
