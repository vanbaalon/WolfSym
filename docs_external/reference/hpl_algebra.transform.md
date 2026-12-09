# hpl_algebra.transform

> `transform(word, x, kind)`  
> H(word; f(x)) as HPLs of x with MZV constants, for kind "1-x" (letters 0, 1), "-x" or "(1-x)/(1+x)".

*Module:* `wolfsymb.hpl_algebra`

## Details

- Recursive on the first letter: d H(a w; f(x)) = f_a(f) f′ dx H(w; f(x)) is a combination of the kernels 1/x, 1/(1 ∓ x), and the constant is the regularised value at x = 0.
- For (1 − x)/(1 + x) the base point is tangential with 1 − f ≈ 2x, so the constants use H(1; 1) = −log 2.
- x → 1/x needs a branch prescription and is not provided.

## Examples

### Basic examples

```python
transform([1, 0], x, '1-x')
```
```text
= hpl(x, 0, 1) - pi^2 / 6
```

```python
transform([0, 1], x, '-x')
```
```text
= -hpl(x, 0, -1)
```

```python
transform([0], x, '(1-x)/(1+x)')
```
```text
= log(1 - x) - log(x + 1)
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

[`hpl_algebra.at_one`](hpl_algebra.at_one.md) · [`hpl_algebra.series`](hpl_algebra.series.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
