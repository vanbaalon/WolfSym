# carlsonRF

> `carlsonRF(x, y, z)`  
> Carlson's R_F = ½∫₀^∞ dt/√((t+x)(t+y)(t+z)).
>
> `carlsonRD(x, y, z)`  
> R_D(x, y, z) = R_J(x, y, z, z).
>
> `carlsonRJ(x, y, z, p)`  
> R_J = (3/2)∫₀^∞ dt/((t+p)√((t+x)(t+y)(t+z))).
>
> `carlsonRC(x, y)`  
> R_C(x, y) = R_F(x, y, y), elementary.
>
> `carlsonRG(x, y, z)`  
> the symmetric integral of the second kind.

*Module:* `wolfsymb`

## Details

- Homogeneous (R_F of degree −1/2, R_D and R_J −3/2) and symmetric; the forms definite elliptic integrals are reduced to (`elliptic.definite`).
- R_C with y < 0 ≤ x and R_J with p < 0 ≤ x, y, z are Cauchy principal values, as in Mathematica.
- Partial derivatives in every argument (DLMF 19.18).

## Examples

### Basic examples

```python
evaluate(carlsonRF(1, 2, 3), backend='arb', digits=20)
```
```text
= 0.72694593546890819854
```

```python
evaluate(carlsonRC(1, 2), backend='arb', digits=20)  # pi/4
```
```text
= 0.78539816339744830962
```

```python
diff(carlsonRF(x, y, t), x)
```
```text
= -carlsonRD(y, t, x) / 6
```

### Properties and relations

```python
from wolfsymb.elliptic import to_carlson
to_carlson(ellipticK(m))
```
```text
= carlsonRF(0, 1 - m, 1)
```

### Scripts

```ws
N(carlsonRF(1, 2, 3), 10)
N(carlsonRC(1, 2), 10)
N(carlsonRD(1, 2, 3), 10)
N(carlsonRG(1, 2, 3), 10)
N(carlsonRJ(1, 2, 3, 4), 10)
```
```text
0.7269459355
0.7853981634
0.2904602810
1.401847100
0.2398480997
```

## Algorithms and credits

- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10 (1995)
  13-26, [arXiv:math/9409227](https://arxiv.org/abs/math/9409227); reduction formulas: NIST DLMF §19.29
  (the third-kind formula 19.29.8 with S_α5 checked numerically), §19.7 (changes of the characteristic of Π).
- Values: Arb (F. Johansson), `acb_elliptic_*`.

## Related functions

[`ellipticF`](ellipticF.md) · [`elliptic.to_carlson`](elliptic.to_carlson.md) · [`elliptic.definite`](elliptic.definite.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
