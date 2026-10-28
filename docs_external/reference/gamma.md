# gamma

> `gamma(z)`  
> Euler's Gamma function Γ(z) (FacetIR head `Gamma`).
>
> `gamma(a, z)`  
> the upper incomplete Gamma function Γ(a, z) = ∫_z^∞ t^(a−1) e^(−t) dt (Mathematica `Gamma[a, z]`).
>
> `gamma(a, z0, z1)`  
> the generalized form Γ(a, z0) − Γ(a, z1) = ∫_(z0)^(z1) …; the regularized Q(a, z) is `gammaRegularized`.

*Module:* `wolfsymb`

## Details

- L0: Γ(n) = (n − 1)! for integers 1 ≤ n ≤ 1000; nothing else (Γ(1/2) stays).
- Incomplete Γ(a, z), principal branch with the cut z ∈ (−∞, 0] (on it the value is the limit from above, as Mathematica); entire in a. As Mathematica, L0 keeps Γ(n, z), Γ(m + 1/2, z), Γ(0, z) and symbolic orders unevaluated and evaluates only Γ(1, z) = e^(−z) and Γ(a, 0) = Γ(a) for a number with Re a > 0 (the values at z = 0 for Re a ≤ 0 are infinite or indeterminate in Mathematica and stay unevaluated here). `functionExpand` gives the closed forms Γ(n, z) = (n − 1)! e^(−z) Σ_(k<n) z^k/k! (1 ≤ n ≤ 30), Γ(m + 1/2, z) from Γ(1/2, z) = √π erfc(√z) by Γ(a + 1, z) = a Γ(a, z) + z^a e^(−z) (DLMF 8.4, 8.8.1; m ≤ 20) and Γ(0, z) = E₁(z); `simplify` and `fullSimplify` use them when the result is strictly smaller (Γ(3, z) − e^(−z)(z² + 2z + 2) → 0). `simplify` also applies Γ(a, 0) = Γ(a) under 0 < a and Γ(a + 1, z) − a Γ(a, z) = z^a e^(−z). ∂_z Γ(a, z) = −z^(a−1) e^(−z); ∂_a is a derivative head. `series` at z → ∞ gives z^(a−1) e^(−z) Σ_k (a − 1)⋯(a − k) z^(−k) (DLMF 8.11.2); at z = 0 (a not a positive integer) it is refused (z^a is not a Taylor term); the limit z → +∞ is 0 for any fixed a (also symbolic: |z^a| = z^(Re a) and e^(−z) beats every power, so `limit(z^a exp(-z), z, oo)` is 0). Numerically: Arb's `acb_hypgeom_gamma_upper`; checked against mpmath `gammainc` at 240 random points (negative and complex a, z near the cut).
- Γ' = Γ ψ with ψ = polygamma(0, ·).
- Series: at a regular point through log Γ(a₀ + h) = log Γ(a₀) + Σ ψ⁽ᵏ⁻¹⁾(a₀) hᵏ/k!, with ψ⁽ᵐ⁾ at positive integers in closed form (γ_E, ζ values); at the poles a₀ = −m by Γ(a) = Γ(a + m + 1)/∏(a + j); at an infinite argument by Stirling's series, the divergent part exp(u (log u − 1)) becoming the prefactor, so that ratios give u^(a−b)(1 + …).
- Numerically: Arb's `acb_gamma`.
- The Python name is `gamma`; in text (`parse`, scripts) `gamma(x)` is the built-in `Gamma(x)`, while a bare `gamma` stays a symbol (a user function needs another name). Mathematica: `Gamma[z]`.

## Definition

$\Gamma(z) = \int_0^\infty t^{z-1} e^{-t}\,dt$ ($\operatorname{Re} z > 0$); $\log\Gamma(a) \sim (a - \tfrac12)\log a - a + \tfrac12\log 2\pi + \sum_{k\ge1}\frac{B_{2k}}{2k(2k-1)a^{2k-1}}$.

## Examples

### Basic examples

```python
gamma(5), gamma(Fraction(1, 2))
```
```text
= (24, Gamma(1/2))
```

```python
diff(gamma(x), x)
```
```text
= Gamma(x) * polygamma(0, x)
```

```python
series(gamma(x), x, 0, 1)
```
```text
= 1 / x - EulerGamma + x * (pi^2 / 12 + EulerGamma^2 / 2) + O(x^2)
```

```python
gamma(2, x), gamma(Fraction(1, 2), x)
```
```text
= (Gamma(2, x), Gamma(1/2, x))
```

```python
function_expand(gamma(2, x)), function_expand(gamma(Fraction(1, 2), x))
```
```text
= (exp(-x) * (x + 1), sqrt(pi) * erfc(sqrt(x)))
```

```python
diff(gamma(a, x), x)
```
```text
= -x^(a - 1) * exp(-x)
```

```ws
gamma(a, z) - gamma(a, z + 1)
gamma(a, 0)
```
```text
Gamma(a, z) - Gamma(a, z + 1)
Gamma(a, 0)
```

### Scope

```python
evaluate(gamma(Fraction(1, 3), 2), backend='arb', digits=30)
```
```text
= 0.0681364144414591361659959249100
```

```python
evaluate(gamma(Fraction(1, 3), -2), backend='arb', digits=30)
```
```text
= -1.08786823006003888595234311159 + -6.52430069887195464647279478464*I
```

```python
series(gamma(a, u), u, oo, 3)
```
```text
= u^(a - 1) * exp(-u) * (1 + (a - 1) / u + (a^2 - 3 * a + 2) / u^2 + (a^3 - 6 * a^2 + 11 * a - 6) / u^3 + O(1 / u^4))
```

```python
limit(gamma(Fraction(1, 3), u), u, oo)
```
```text
= 0
```

```python
limit(u**a*exp(-u), u, oo)
```
```text
= 0
```

```python
simplify(gamma(a + 1, x) - a*gamma(a, x))
```
```text
= x^a * exp(-x)
```

```python
simplify(gamma(a, 0) - gamma(a), assumptions='a > 0')
```
```text
= 0
```

```python
series(gamma(1 + x), x, 0, 2)
```
```text
= 1 - EulerGamma * x + x^2 * (pi^2 / 12 + EulerGamma^2 / 2) + O(x^3)
```

```python
series(gamma(x), x, -1, 1)
```
```text
= -1 / (x + 1) + (EulerGamma - 1) + (EulerGamma - pi^2 / 12 - EulerGamma^2 / 2 - 1) * (x + 1) + O((x + 1)^2)
```

```python
series(gamma(u), u, oo, 2)
```
```text
= exp(u * (log(u) - 1)) * (sqrt(2 * pi) / sqrt(u) + sqrt(2 * pi) / (12 * u^(3/2)) + O(1 / u^(5/2)))
```

```python
series(gamma(u + a) / gamma(u + b), u, oo, 1)
```
```text
= u^(a - b) * (1 + (a^2 / 2 - b^2 / 2 - a / 2 + b / 2) / u + O(1 / u^2))
```

```python
evaluate(gamma(Fraction(1, 3)), backend='arb', digits=30)
```
```text
= 2.67893853470774763365569294097
```

### Properties and relations

```python
zeta_reduce(series(log(gamma(1 + x)), x, 0, 4))
```
```text
= -EulerGamma * x + pi^2 * x^2 / 12 - x^3 * zeta(3) / 3 + pi^4 * x^4 / 360 + O(x^5)
```

### Possible issues

With Gamma(u) alone in the denominator the prefactor is not merged (see the issue list):


```python
series(gamma(u + a) / gamma(u), u, oo, 1)
```
```text
= u^(-(1/2 - a)) * (sqrt(u) + (a^2 / 2 - a / 2) / sqrt(u) + O(1 / u^(3/2)))
```

### Scripts

```ws
gamma(5)
N(gamma(1/3), 12)
```
```text
24
2.67893853471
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

[`polygamma`](polygamma.md) · [`series`](series.md) · [`asymptotic`](asymptotic.md) · [`evaluate`](evaluate.md) · [`zeta`](zeta.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
