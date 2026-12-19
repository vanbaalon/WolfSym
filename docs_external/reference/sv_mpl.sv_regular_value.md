# sv_mpl.sv_regular_value

> `sv_regular_value(expr, u, point, ubar=None, external=None)`  
> the constant term of expr at u = point with log|u − point|² → 0, in svmpl(z, w) with letters free of z.

*Module:* `wolfsymb.sv_mpl`

## Details

- z = external: by default the point when it is a symbol, else the only symbol in the letters. At infinity ('oo') log|1/u|² → 0.

## Examples

### Basic examples

```python
sv_regular_value(parse('svmpl(u,z,0)'), 'u', 'z')
```
```text
= -2 * svmpl(z, 0, 0)
```

```python
sv_regular_value(parse('svmpl(u,z,1)'), 'u', 'oo')
```
```text
= -svmpl(z, 1, 0)
```

### Options

```python
sv_regular_value(parse('ub*svmpl(u,z,a)/(ub-2)'), 'u', 1, ubar='ub', external='z')
```
```text
= svmpl(z, 1) * (svmpl(a, 0) - svmpl(a - 1, 0)) + svmpl(z, a) * (svmpl(a - 1, 0) - svmpl(a, 0)) - svmpl(1, 0, a) + svmpl(z, a, 0) - svmpl(z, a, 1)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `ubar` |  | `None` |  |
| `external` |  | `None` |  |

## Algorithms and credits

- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`sv_mpl.sv_convolve_log`](sv_mpl.sv_convolve_log.md)

## Guides

[Perturbative world-sheet saddles](guide-worldsheet-saddle.md) · [Multiloop Feynman integrals](guide-multiloop.md)
