# ellipticF

> `ellipticF(phi, m)`  
> the incomplete elliptic integral of the first kind ∫₀^φ dθ/√(1 − m sin²θ).
>
> `ellipticE(phi, m)`  
> the incomplete integral of the second kind ∫₀^φ √(1 − m sin²θ) dθ (ellipticE(m) is the complete one).

*Module:* `wolfsymb`

## Details

- Mathematica's conventions: `EllipticF[φ, m]`, `EllipticE[φ, m]`; G&R's F(φ, k) is ellipticF(φ, k²) (`elliptic.GR`).
- Quasi-periodic: F(φ + π|m) = F(φ|m) + 2K(m). Branch points where 1 − m sin²φ = 0.
- Derivatives in φ and m in closed form; values certified by Arb.

## Examples

### Basic examples

```python
evaluate(ellipticF(Fraction(1, 2), Fraction(1, 3)), backend='arb', digits=20)
```
```text
= 0.50684775626543110920
```

```python
diff(ellipticF(phi, m), phi)
```
```text
= 1 / sqrt(1 - m * sin(phi)^2)
```

```python
ellipticF(0, m), ellipticE(phi, 0)
```
```text
= (0, phi)
```

### Properties and relations

```python
integrate(1/sqrt(1 - k**2*sin(x)**2), x)
```
```text
= ellipticF(x, k^2)
```

```python
diff(ellipticE(phi, m), m)
```
```text
= (ellipticE(phi, m) - ellipticF(phi, m)) / (2 * m)
```

### Scripts

```ws
N(ellipticF(1, 1/2), 10)
```
```text
1.083216773
```

## Conventions

- parameter m = k^2, not the modulus k

## Algorithms and credits

- B. C. Carlson, "Numerical computation of real or complex elliptic integrals", Numer. Algorithms 10 (1995)
  13-26, [arXiv:math/9409227](https://arxiv.org/abs/math/9409227); reduction formulas: NIST DLMF §19.29
  (the third-kind formula 19.29.8 with S_α5 checked numerically), §19.7 (changes of the characteristic of Π).
- Values: Arb (F. Johansson), `acb_elliptic_*`.

## Related functions

[`ellipticK`](ellipticK.md) · [`ellipticPi`](ellipticPi.md) · [`carlsonRF`](carlsonRF.md) · [`elliptic.GR`](elliptic.GR.md)

## Guides

[Integration, summation and elliptic integrals](guide-integration.md)
