# hpl_algebra.svhpl

> `svhpl(word, z)`  
> Brown's single-valued HPL L(word; z) (letters 0, 1) as Σ c hpl(z, u) hpl(conjugate(z), v) with MZV coefficients.

*Module:* `wolfsymb.hpl_algebra`

## Details

- L(z) = L_X(z) L̃_Y(z̄), where y_0 = x_0 and y_1 solves Z̃(x_0, y_1)^(−1) y_1 Z̃(x_0, y_1) = Z^(−1) x_1 Z with Z the Drinfeld associator (regularised HPLs at 1); y_1 is computed once per weight and cached.
- L is real analytic and single-valued on C ∖ {0, 1}, with ∂_z L(a w; z) = f_a(z) L(w; z); L01 − L10 = 4 i D(z), with D the Bloch–Wigner dilogarithm.

## Examples

### Basic examples

```python
svhpl([0, 1], z)
```
```text
= hpl(z, 0, 1) - log(z) * log(1 - conjugate(z)) + hpl(conjugate(z), 1, 0)
```

```python
svhpl([0, 0, 1, 1], z)
```
```text
= hpl(conjugate(z), 1, 1) * log(z)^2 / 2 - hpl(z, 0, 0, 1) * log(1 - conjugate(z)) + hpl(conjugate(z), 1, 1, 0) * log(z) + 2 * log(1 - conjugate(z)) * zeta(3) + hpl(z, 0, 0, 1, 1) + hpl(conjugate(z), 1, 1, 0, 0)
```

### Options

```python
svhpl([0, 1], z, zbar=parse('zb'), convention='G')
```
```text
= log(z) * log(1 - zb) - hpl(z, 0, 1) - hpl(zb, 1, 0)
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

## Related functions

[`hpl_algebra.at_one`](hpl_algebra.at_one.md) · [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
