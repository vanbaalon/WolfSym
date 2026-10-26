# ellipticPi

> `ellipticPi(n, m)`  
> the complete elliptic integral of the third kind Π(n|m).
>
> `ellipticPi(n, phi, m)`  
> the incomplete integral ∫₀^φ dθ/((1 − n sin²θ)√(1 − m sin²θ)).

*Module:* `wolfsymb`

## Details

- Mathematica: `EllipticPi[n, m]`, `EllipticPi[n, φ, m]`; for real n > 1 the complete integral is the Cauchy principal value, as in Mathematica.
- G&R's Π(φ, n, k) is ellipticPi(n, φ, k²) with the same sign of n.

## Examples

### Basic examples

```python
evaluate(ellipticPi(Fraction(1, 5), Fraction(1, 3)), backend='arb', digits=20)
```
```text
= 1.9495519556316587205
```

```python
ellipticPi(0, m)
```
```text
= ellipticK(m)
```

```python
diff(ellipticPi(n, phi, m), phi)
```
```text
= 1 / (sqrt(1 - m * sin(phi)^2) * (1 - n * sin(phi)^2))
```

### Possible issues

```python
# n > 1: the principal value (real), as Mathematica
evaluate(ellipticPi(2, Fraction(1, 3)), backend='arb', digits=15)
```
```text
= -0.174275320752608
```

### Scripts

```ws
N(ellipticPi(1/3, 1/2), 10)
```
```text
2.310794991
```

## Conventions

- parameter m = k^2; characteristic n with 1 - n sin^2 in the denominator

## Algorithms and credits

- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10 (1995)
  13-26, [arXiv:math/9409227](https://arxiv.org/abs/math/9409227); reduction formulas: NIST DLMF §19.29
  (the third-kind formula 19.29.8 with S_α5 checked numerically), §19.7 (changes of the characteristic of Π).
- Values: Arb (F. Johansson), `acb_elliptic_*`.

## Related functions

[`ellipticF`](ellipticF.md) · [`ellipticK`](ellipticK.md) · [`carlsonRF`](carlsonRF.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
