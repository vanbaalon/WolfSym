# mzv_motivic.zeta_sv_expand

> `zeta_sv_expand(e)`  
> every zetaSV(...) in e written in ordinary MZVs (Data Mine basis), expanded.
>
> `zeta_sv_expand(e, even_basis="zeta")`  
> writes ζ(2) instead of π²/6 where it occurs.

*Module:* `wolfsymb.mzv_motivic`

## Examples

### Basic examples

```python
zeta_sv_expand(zeta_sv(5, 3))
```
```text
= -10 * zeta(3) * zeta(5)
```

```python
zeta_sv_expand(zeta_sv(3) * zeta_sv(5) - zeta_sv(4))
```
```text
= 4 * zeta(3) * zeta(5)
```

### Options

```python
zeta_sv_expand(zeta_sv(3, 3), even_basis='zeta')
```
```text
= 2 * zeta(3)^2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `even_basis` | str | `'pi'` |  |

## Algorithms and credits

F. Brown, *Single-valued motivic periods and multiple zeta values*, Forum Math. Sigma 2 (2014),
[arXiv:1309.5309](https://arxiv.org/abs/1309.5309); O. Schnetz, *Graphical functions and single-valued multiple
polylogarithms*, Commun. Number Theory Phys. 8 (2014), [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`mzv_motivic.to_zeta_sv`](mzv_motivic.to_zeta_sv.md) · [`zeta_reduce`](zeta_reduce.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
