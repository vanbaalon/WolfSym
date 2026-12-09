# mzv_motivic.zeta_sv

> `zeta_sv(s1, ..., sk)`  
> the single-valued MZV zetaSV(s1, …, sk) = sv(ζ(s1, …, sk)) as an expression.

*Module:* `wolfsymb.mzv_motivic`

## Details

- Brown's single-valued map sv is a ring homomorphism with sv(ζ(2)) = 0 and sv(ζ(2n+1)) = 2ζ(2n+1); in the f-alphabet sv(w) = Σ_{uv=w} u ш ṽ, f2 ↦ 0.
- Index order: s1 on the largest summation index; Brown writes the reverse (his ζ_sv(3,5) is zeta_sv(5, 3)). Mathematica: `ZetaSV[s1, ...]`.

## Examples

### Basic examples

```python
zeta_sv(5, 3)
```
```text
= zetaSV(5, 3)
```

```python
zeta_sv_expand(zeta_sv(3, 5, 3))
```
```text
= 2 * pi^6 * zeta(5) / 189 - 2 * pi^4 * zeta(7) / 15 - 30 * pi^2 * zeta(9) - 10 * zeta(3)^2 * zeta(5) - 4 * zeta(5, 3, 3) + 299 * zeta(11)
```

## Algorithms and credits

F. Brown, *Single-valued motivic periods and multiple zeta values*, Forum Math. Sigma 2 (2014),
[arXiv:1309.5309](https://arxiv.org/abs/1309.5309); O. Schnetz, *Graphical functions and single-valued multiple
polylogarithms*, Commun. Number Theory Phys. 8 (2014), [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).

## Related functions

[`mzv_motivic.zeta_sv_expand`](mzv_motivic.zeta_sv_expand.md) · [`mzv_motivic.to_zeta_sv`](mzv_motivic.to_zeta_sv.md) · [`mzv_motivic.zeta_sv_numeric`](mzv_motivic.zeta_sv_numeric.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
