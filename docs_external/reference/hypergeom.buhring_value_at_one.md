# hypergeom.buhring_value_at_one

> `hypergeom.buhring_value_at_one(a_list, b=b_list, digits=20)`  
> F(1) of q+1Fq by Bühring's generalized Gauss formula with Levin acceleration (mpmath; a heuristic cross-check), or None where it does not apply.
>
> `hypergeom.buhring_coefficients(a_list, b=b_list, nmax=3, digits=20)`  
> the coefficients g_n(0), g_n(s) of Bühring's continuation formula at z = 1.

*Module:* `wolfsymb.hypergeom`

## Details

- buhring_value_at_one: None when Re s ≤ 0 or Re a_j ≤ 0 for j ≥ 3; for q ≥ 3 the k-series mixes several algebraic rates and Levin's transform is unreliable, so None unless force=True.
- buhring_coefficients: g_n(s) terminate exactly; g_n(0) by the k-series with Levin's u-transform (kmax terms; for q = 2 the closed form through a 3F2 at unit argument). The certified values are the connection constants of hyper_unit_argument and pfq_near_one.

## Examples

### Basic examples

```python
buhring_value_at_one([r(1, 3), r(1, 2), r(1, 5)], b=[r(3, 2), r(7, 4)], digits=15)
```
```text
= (1.0164411383535630511099448853513249623354770474958 + 0.0j)
```

```python
pfq_near_one([r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)], 1, digits=15)
```
```text
= [1.016441138353563051109769951942261229881878980548805995653634180078029085 +/- 1.18e-74] + [+/- 1.18e-74]*I
```

```python
buhring_coefficients([r(1, 3), r(1, 2), r(1, 5)], b=[r(3, 2), r(4, 3)], nmax=2, digits=10)['gs']
```
```text
= [mpc(real='3.1880859111102798980588599138396888912736874988148709', imag='0.0'), mpc(real='3.9092005814804622559531258467319994738236882425943914', imag='0.0')]
```

### Options

```python
buhring_value_at_one([r(1, 3), r(1, 2), r(1, 5), r(1, 7)], b=[r(3, 2), r(7, 4), r(5, 4)], digits=10, force=True)
```
```text
= (1.0108591826598081163429936202449205316973061723719 + 0.0j)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `b` |  | `None` | the lower parameters (when F is the list of upper parameters) |
| `digits` | int | `20` | working digits |
| `force` | bool | `False` | True also tries q ≥ 3, where the acceleration is unreliable |

## Algorithms and credits

- W. Bühring, "The behavior at unit argument of the hypergeometric function 3F2", SIAM J. Math. Anal. 18 (1987)
  1227-1234; "Generalized hypergeometric functions at unit argument", Proc. AMS 114 (1992) 145-153; W. Bühring
  and H. M. Srivastava, arXiv:math/0102032 (eqs. 2.9-2.16: Nørlund's coefficients and the continuation formula,
  3.1: g_0(s) = Γ(−s), 3.15: 3F2 constants through a 3F2 at unit argument, 4.1-4.5: the zero-balanced case).
- N. E. Nørlund, "Hypergeometric functions", Acta Math. 94 (1955) 289-349; DLMF 16.4, 16.11.
- Certified values: the HG3 path transport (canonical Frobenius basis at z = 1, Mezzarobba's design); the closed
  forms are checked against those balls; Bühring's series (Levin's u-transform) and mpmath are independent
  cross-checks.

## Related functions

[`hypergeom.pfq_near_one`](hypergeom.pfq_near_one.md) · [`hypergeom.hyper_unit_argument`](hypergeom.hyper_unit_argument.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
