# sv_mpl.sv_expand

> `sv_expand(expr, zbar=None)`  
> single-valued multiple polylogarithms svmpl(z, a1, …, an) (PolyLogTools' cG) with arbitrary constant letters as sums of G(u; z) G(v; z̄).

*Module:* `wolfsymb.sv_mpl`

## Details

- With 𝓛(z) = Σ_w 𝒢(w; z) w = L_X(z) L̃_Y(z̄), single-valuedness fixes y_a = 𝓛(a)⁻¹ x_a 𝓛(a), 𝓛(a) the regularised value at the letter a: the constants are single-valued values of lower weight (MZVs for letters 0, 1, Euler sums for 0, ±1, otherwise svmpl(1, …)); svmpl(a, 0) = log|a|².
- Normalisation: svmpl(z, a) = log|1 − z/a|² for a ≠ 0 and svmpl(z, 0) = log|z|²; log|z − a|² is sv_log(z, a).
- sv_dz, sv_dzbar: the Wirtinger derivatives, ∂̄𝓛 = 𝓛 Σ_a y_a/(z̄ − ā); sv_conjugate: the complex conjugate in the same functions; sv_shift: the functions of z − c or 1/z; sv_series: the expansion at any point; sv_map: the single-valued map on mpl, hpl, polyLog, log, ζ.
- The conjugate of a symbolic letter a is conjugate(a). svmpl evaluates numerically for complex letters.

## Examples

### Basic examples

```python
sv_expand(parse('svmpl(z, a, b)'), 'zb')
```
```text
= mpl(z, a) * mpl(zb, conjugate(b)) - mpl(zb, conjugate(a)) * svmpl(b, 0) + mpl(zb, conjugate(a)) * svmpl(a - b, 0) + mpl(zb, conjugate(b)) * svmpl(a, 0) - mpl(zb, conjugate(b)) * svmpl(a - b, 0) + mpl(z, a, b) + mpl(zb, conjugate(b), conjugate(a))
```

```python
sv_dzbar(parse('svmpl(z, a, b)'), 'z')
```
```text
= svmpl(z, a) / (conjugate(z) - conjugate(b)) + (conjugate(a) * svmpl(a - b, 0) - conjugate(a) * svmpl(a, 0) + conjugate(b) * svmpl(b, 0) - conjugate(b) * svmpl(a - b, 0) + conjugate(z) * svmpl(a, 0) - conjugate(z) * svmpl(b, 0)) / (conjugate(a) * conjugate(b) - conjugate(a) * conjugate(z) - conjugate(b) * conjugate(z) + conjugate(z)^2)
```

```python
sv_series(parse('svmpl(z, 0, 1)'), 'z', 'oo', 1)
```
```text
= L^2 / 2 + L / conjugate(z) + 1 / z - 1 / conjugate(z)
```

```python
sv_map(parse('polyLog(2, x) + zeta(3)'))
```
```text
= 2 * zeta(3) - svmpl(x, 0, 1)
```

### Options

```python
sv_expand(parse('svmpl(z, a)'), zbar='zb')
```
```text
= mpl(z, a) + mpl(zb, conjugate(a))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `zbar` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_integrate`](sv_mpl.sv_integrate.md) · [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
