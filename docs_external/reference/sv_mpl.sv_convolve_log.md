# sv_mpl.sv_convolve_log

> `sv_convolve_log(rho, v, u, vbar=None, log_radii=None, external=None)`  
> ∫_ℂ d²v/π log|u − v|² ρ(v) as a single-valued function of u: the solution of ∂_u ∂_ū C = ρ.

*Module:* `wolfsymb.sv_mpl`

## Details

- Prescription: the cutoff of sv_plane_integral with regularization='LogCutoff', that is the finite part of the integral over |v − a| > ε r_a (a = 0 and the singular points of ρ) and |v| < 1/(ε r). With r = 1 the expansion of C at a has no term proportional to log|u − a|² alone, and that at infinity no constant.
- The constants are written in svmpl(z, w), z = external: by default the only symbol in the letters of ρ.

## Examples

### Basic examples

```python
sv_convolve_log(parse('1/(v*conjugate(v))'), 'v', 'u')
```
```text
= svmpl(u, 0, 0)
```

```python
sv_convolve_log(parse('1/((v-z)*(conjugate(v)-1))'), 'v', 'u')
```
```text
= svmpl(u, z, 1) - svmpl(u, z) * svmpl(z, 1) - svmpl(z, 0, 1)
```

### Options

```python
sv_convolve_log(parse('1/(v*vb)'), 'v', 'u', vbar='vb', log_radii={0: 'k'})
```
```text
= svmpl(u, 0, 0) - k * svmpl(u, 0)
```

```python
sv_convolve_log(parse('svmpl(v,a)/((v-z)*(conjugate(v)-1))'), 'v', 'u', external='z')
```
```text
= svmpl(a, 0)^3 / 6 + svmpl(u, z) * (svmpl(z, 1) * (svmpl(a, 0) - svmpl(a - 1, 0)) + svmpl(z, a) * svmpl(a - 1, 0) - svmpl(z, a, 1)) + svmpl(u, z, 1) * (svmpl(a - 1, 0) - svmpl(a, 0)) - svmpl(u, z, a) * svmpl(a - 1, 0) + svmpl(z, 0, 1) * (svmpl(a, 0) - svmpl(a - 1, 0)) + svmpl(z, 0, a) * svmpl(a - 1, 0) + svmpl(z, a) * (svmpl(a, 0)^2 / 2 - svmpl(1, 0, a)) + svmpl(1, 0, 0, a) + svmpl(u, z, a, 1) - svmpl(z, 0, a, 1) - svmpl(z, a, 0, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `vbar` |  | `None` |  |
| `log_radii` |  | `None` | Cutoff as in sv_plane_integral(..., regularization="LogCutoff"): the finite part of the integral over \|v - a\| > eps r_a (a = 0 and the singular points of rho), \|v\| < 1/(eps r), log_radii={a: log(r_a^2)}. The constants are in svmpl(z, w), z = external (default: the only symbol in the letters of rho). |
| `external` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_plane_integral_sv`](sv_mpl.sv_plane_integral_sv.md) · [`sv_mpl.sv_regular_value`](sv_mpl.sv_regular_value.md)

## Guides

[Perturbative world-sheet saddles](guide-worldsheet-saddle.md) · [Multiloop Feynman integrals](guide-multiloop.md)
