# mzv_motivic.zeta_coaction

> `zeta_coaction(e, r)`  
> the infinitesimal motivic coaction D_r(e), r odd ≥ 3, as [(h, X_h)]: D_r(e) = Σ h ⊗ X_h over the weight-r Data Mine generators h.

*Module:* `wolfsymb.mzv_motivic`

## Details

- D_r I(a0; a1…aN; aN+1) = Σ_p I^L(a_p; a_{p+1}…a_{p+r}; a_{p+r+1}) ⊗ I(a0; a1…a_p, a_{p+r+1}…aN; aN+1) on iterated integrals (shuffle-regularised), extended to products by the Leibniz rule; the left factor is read modulo products and ζ(2).
- Mathematica: `WolfSymbZetaCoaction[e, r]` gives Σ CircleTimes[h, X_h].

## Examples

### Basic examples

```python
zeta_coaction(zeta(3) * zeta(5), 3)
```
```text
= [(zeta(3), zeta(5))]
```

```python
zeta_coaction(zeta(3, 5, 3), 3)
```
```text
= [(zeta(3), zeta(5, 3))]
```

## Algorithms and credits

F. Brown, *Mixed Tate motives over Z*, Ann. of Math. 175 (2012), [arXiv:1102.1312](https://arxiv.org/abs/1102.1312);
F. Brown, *On the decomposition of motivic multiple zeta values* (2012), [arXiv:1102.1310](https://arxiv.org/abs/1102.1310);
A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative geometry*, Duke Math. J. 128 (2005).

## Related functions

[`mzv_motivic.zeta_derivative`](mzv_motivic.zeta_derivative.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
