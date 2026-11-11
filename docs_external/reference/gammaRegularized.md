# gammaRegularized

> `gammaRegularized(a, z)`  
> the regularized upper incomplete gamma function Q(a, z) = Γ(a, z)/Γ(a) (Mathematica `GammaRegularized[a, z]`).

*Module:* `wolfsymb`

## Details

- Entire in a (finite at a = 0, −1, −2, …, where it is 0), principal branch with the cut z ∈ (−∞, 0]. L0: Q(a, 0) = 1 for a number with Re a > 0, Q(n, z) = e^(−z) Σ_(k<n) z^k/k! for integers 1 ≤ n ≤ 30, Q(1/2, z) = erfc(√z). ∂_z Q = −z^(a−1) e^(−z)/Γ(a); ∂_a is a derivative head. `series` at z → ∞ is z^(a−1) e^(−z)/Γ(a) (1 + (a − 1)/z + …). Numerically: Arb's `acb_hypgeom_gamma_upper` with the regularization flag; checked against mpmath `gammainc(..., regularized=True)`.
- Q(a, z) + P(a, z) = 1 with the lower regularized function P; `gamma(a, z)` is the unregularized Γ(a, z).

## Definition

$Q(a, z) = \frac{1}{\Gamma(a)} \int_z^\infty t^{a-1} e^{-t}\,dt$.

## Examples

### Basic examples

```python
gammaRegularized(3, x), gammaRegularized(Fraction(1, 2), x)
```
```text
= (exp(-x) * (x^2 + 2 * x + 2) / 2, erfc(sqrt(x)))
```

```python
diff(gammaRegularized(a, x), x)
```
```text
= -x^(a - 1) * exp(-x) / Gamma(a)
```

```ws
gammaRegularized(a, 0)
N(gammaRegularized(1/3, 2), 20)
```
```text
gammaRegularized(a, 0)
0.025434108904963104978
```

### Scope

```python
evaluate(gammaRegularized(Fraction(-1, 2), 1), backend='arb', digits=25)
```
```text
= -0.05025454166001222101135476
```

```python
evaluate(gammaRegularized(0, 1), backend='arb', digits=25)
```
```text
= 0
```

```python
simplify(gammaRegularized(a, 0), assumptions='a > 0')
```
```text
= 1
```

## Algorithms and credits

- Ball (midpoint–radius) arithmetic: FLINT/Arb, F. Johansson, *Arb: efficient arbitrary-precision
  midpoint-radius interval arithmetic*, IEEE Trans. Comput. 66 (2017),
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831). Elementary functions, Γ (`acb_gamma`), ζ (`acb_zeta`),
  ψ⁽ᵐ⁾ (`acb_polygamma`) and Stieltjes constants (`acb_dirichlet_stieltjes`) are Arb's.
- The precision starts at about 3.32 × digits + 36 bits and is doubled (up to 8 times) until the ball
  has the requested relative accuracy; a ball around 0 with radius below 2^−(3.32·digits + 4) counts as 0.

## Related functions

[`gamma`](gamma.md) · [`erf`](erf.md) · [`expIntegralEi`](expIntegralEi.md) · [`evaluate`](evaluate.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
