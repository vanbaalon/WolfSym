# polygamma

> `polygamma(m, z)`  
> the polygamma function ψ⁽ᵐ⁾(z) = dᵐ⁺¹ log Γ(z)/dzᵐ⁺¹; polygamma(0, z) is the digamma ψ(z).

*Module:* `wolfsymb`

## Details

- No L0 values (polygamma(0, 1) stays); `series` gives ψ⁽ᵐ⁾(n) = (−1)^(m+1) m! (ζ(m+1) − H_{n−1}^(m+1)) and ψ(n) = −γ + H_{n−1}.
- ∂_z polygamma(m, z) = polygamma(m + 1, z); the derivative in m is a derivative head.
- Series: at ∞ by the Bernoulli asymptotic series (ψ(u) ~ log u − 1/(2u) − Σ B₂ₖ/(2k u²ᵏ)); at a regular point by Taylor coefficients; the order must be a non-negative integer constant; poles are not supported yet.
- Numerically: Arb's `acb_polygamma`. Mathematica: `PolyGamma[m, z]`.

## Examples

### Basic examples

```python
polygamma(0, 1)
```
```text
= polygamma(0, 1)
```

```python
diff(polygamma(1, x), x)
```
```text
= polygamma(2, x)
```

```python
series(polygamma(0, 1 + x), x, 0, 2)
```
```text
= -EulerGamma + x * zeta(2) - x^2 * zeta(3) + O(x^3)
```

### Scope

```python
series(polygamma(0, u), u, oo, 4)
```
```text
= log(u) - 1 / (2 * u) - 1 / (12 * u^2) + 1 / (120 * u^4) + O(1 / u^5)
```

```python
series(polygamma(1, u), u, oo, 3)
```
```text
= 1 / u + 1 / (2 * u^2) + 1 / (6 * u^3) + O(1 / u^4)
```

```python
evaluate(polygamma(1, Fraction(1, 2)), backend='arb', digits=20)
```
```text
= 4.9348022005446793094
```

### Possible issues

```python
# raises: expansion at a pole
series(polygamma(0, x), x, 0, 1)
```
```text
! UnsupportedDomainError: series: polygamma at a pole is not supported yet
```

### Scripts

```ws
polygamma(0, 1)
N(polygamma(1, 1/4), 20)
diff[x](polygamma(0, x))
```
```text
polygamma(0, 1)
17.197329154507110739
polygamma(1, x)
```

## Algorithms and credits

- Stirling's series log Γ(a) = (a − ½) log a − a + ½ log 2π + Σ B₂ₖ/(2k(2k−1) a^(2k−1)), the asymptotic
  series of ψ⁽ᵐ⁾ and the values ψ(n) = −γ + H_{n−1}, ψ⁽ᵐ⁾(n) = (−1)^(m+1) m! (ζ(m+1) − H_{n−1}^(m+1)):
  NIST DLMF [§5.11](https://dlmf.nist.gov/5.11), [§5.15](https://dlmf.nist.gov/5.15), [§5.4](https://dlmf.nist.gov/5.4).
  Bernoulli numbers: FLINT `arith_bernoulli_number`.
- Laurent series of ζ at s = 1 with the Stieltjes constants γₙ: DLMF [25.2.4](https://dlmf.nist.gov/25.2.E4).
  Their numerical values come from Arb's `acb_dirichlet_stieltjes`: F. Johansson, I. V. Blagouchine,
  *Computing Stieltjes constants using complex integration*, Math. Comp. 88 (2019),
  [arXiv:1804.01679](https://arxiv.org/abs/1804.01679).

- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.

## Related functions

[`gamma`](gamma.md) · [`series`](series.md) · [`zeta`](zeta.md) · [`evaluate`](evaluate.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
