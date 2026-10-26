# hypergeom.pfq_near_one

> `hypergeom.pfq_near_one(a, b, z, digits=30)`  
> a certified ball for q+1Fq(a; b; z) on, near and across |z| = 1, including z = 1 itself when Re(Σb − Σa) > 0 (principal branch, continuous from below on z > 1).

*Module:* `wolfsymb.hypergeom`

## Details

- z = 1: the coefficient of the analytic element t^0 of the Frobenius basis at 1 in the certified connection of the series at 0; |1 − z| < 1/2: the Frobenius elements at 1 transported to z; elsewhere the principal germ (Taylor transport from 0).
- `crosscheck=True` also computes the value by an independent route (Bühring's formula or mpmath at z = 1, the other transport route elsewhere) and raises NoCertifiedMethod on disagreement.
- Re s ≤ 0 at z = 1: UndefinedValueError (a pole-like power, −log(1 − z), or no limit).

## Examples

### Basic examples

```python
pfq_near_one([r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)], 1)
```
```text
= [1.01644113835356305110976995194226122988187898054880599565363418007802908498006883665322363130577333634997863 +/- 3.78e-108] + [+/- 3.78e-108]*I
```

```python
pfq_near_one([r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)], r(11, 10))
```
```text
= [1.0191466823877955037739652154127832014270132711436 +/- 4.76e-50] + [-0.000249812957356815896664493636912616696387722378836 +/- 6.38e-52]*I
```

### Scope

```python
pfq_near_one([r(1, 3), r(1, 2), r(1, 5), r(2, 3)], [r(3, 2), r(7, 4), r(5, 4)], r(3, 5) + I * r(4, 5), digits=20)
```
```text
= [1.003547282587589883065987469 +/- 8.42e-28] + [0.00625048312515259118006356 +/- 8.42e-28]*I
```

### Options

```python
pfq_near_one([r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)], 1, digits=20, crosscheck=True)
```
```text
= [1.0164411383535630511097699519422612298818789805488059956536341800780290849800688366532 +/- 1.33e-86] + [+/- 1.33e-86]*I
```

### Possible issues

```python
try:
    pfq_near_one([r(1, 3), r(1, 2), r(2, 3)], [1, r(1, 2)], 1)
except Exception as exc:
    print(type(exc).__name__)
```
```text
UndefinedValueError
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `crosscheck` | bool | `False` | True also computes the value by an independent route (Buhring's formula or mpmath at z = 1, the other transport route elsewhere) and raises NoCertifiedMethod when they disagree |

## Errors

- `E_UNDEFINED`: z = 1 with Re(Σb − Σa) ≤ 0
- `E_PARAMETER_POLE`: a lower parameter in ℤ≤0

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

[`hypergeom.hyper_unit_argument`](hypergeom.hyper_unit_argument.md) · [`hypergeom.hyper_asymptotic`](hypergeom.hyper_asymptotic.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
