# series

> `series(f, x, a, n)`  
> the series of f at x = a with the terms of exponent ≤ n (Mathematica's `Series[f, {x, a, n}]`).
>
> `series(f, x, a, n, side=-1)`  
> expands for x < a (logarithms as log(a − x)).
>
> `series(f, x, oo, n)`  
> the expansion at x → +∞, in powers of 1/x, through 1/xⁿ.
>
> `series(f, x, a, terms=k)`  
> the first k nonzero terms, however far they are.
>
> `series(f, x)`  
> the series at 0 through x⁶.

*Module:* `wolfsymb`

## Details

- Returns a `Series`, or a `SeriesSum` when the terms of a sum have different non-analytic prefactors.
- In WolfSymb scripts and notebook cells, `series(f, x)`, `series(f, x, a)` and `series(f, x, a, n)` use the same core engine as Python. The binder form `series[x -> a](f) @ need(order(n))` is also supported. Python keyword options such as `terms=k` and `side=-1` belong to Python examples; select the Python kernel for those forms.
- `n` may be a rational (`Fraction(5, 2)`); with a prefactor the order applies to the series part.
- Coefficients are exact and canonical; logarithmic terms appear as log(x) in the coefficients; fractional exponents give Puiseux series. Expansions assume t → 0⁺ along the real axis with principal branches.
- Laziness: coefficients are computed on demand; when leading terms cancel (sin(x) − x, x/(eˣ − 1)), more terms are computed — no order guessing and no restart.
- Coefficients are computed in exact numbers of ℚ(i) when possible, in FLINT rational functions of the parameters next, and in general expressions only when needed. Numeric expressions at orders ≥ 24 at a rational point use FLINT's quasi-linear series arithmetic.
- Special functions: Γ at poles and positive integers (γ_E and ζ values), Stirling's series at an infinite argument (the divergent part becomes the prefactor `exp(u (log(u) − 1))`); ψ⁽ᵐ⁾ by its Bernoulli asymptotic series at ∞; ζ at s = 1 with the Stieltjes constants `stieltjesGamma(n)`; η-functions (asymptotic at ∞, shift relation at the poles); user functions by Taylor coefficients (derivative heads).
- Expansions at −∞ raise: substitute x → −x and expand at `oo`. Essential singularities of sin/cos (sin(x) at ∞) raise `UnsupportedDomainError`.

## Definition

A series of $f$ at $x = a$ (or $x \to +\infty$) is

$$f = P(x)\Big(\sum_{k=k_0}^{N-1} c_k\, t^{k/d}\Big) + O\big(t^{N/d}\big),\qquad t = x - a \ \ (t = 1/x \text{ at } \infty),$$

with exact coefficients $c_k$ (which may contain parameters, constants such as $\log 2$, $\zeta(3)$,
$\gamma_E$, and $\log x$), an exponent denominator $d$ (Puiseux series) and a non-analytic prefactor
$P$ ($x^\alpha$ for symbolic $\alpha$, $\exp$ of a principal part, or 1).

## Examples

### Basic examples

```python
series(sin(x) / x, x, 0, 6)
```
```text
= 1 - x^2 / 6 + x^4 / 120 - x^6 / 5040 + O(x^7)
```

```python
series(1/(1 - x), x, oo, 4)
```
```text
= -1 / x - 1 / x^2 - 1 / x^3 - 1 / x^4 + O(1 / x^5)
```

```python
series(log(x), x, 1, 3)
```
```text
= x - 1 - (x - 1)^2 / 2 + (x - 1)^3 / 3 + O((x - 1)^4)
```

### Scope

Puiseux series and logarithmic terms:


```python
series(sqrt(x + x**2), x, 0, 3)
```
```text
= sqrt(x) + x^(3/2) / 2 - x^(5/2) / 8 + O(x^(7/2))
```

```python
series(x**x, x, 0, 2)
```
```text
= 1 + x * log(x) + x^2 * log(x)^2 / 2 + O(x^3)
```

Symbolic parameters and non-analytic prefactors:


```python
series((1 + x)**a, x, 0, 2)
```
```text
= 1 + a * x + x^2 * (a^2 / 2 - a / 2) + O(x^3)
```

```python
series(x**a * (1 + x), x, 0, 3)
```
```text
= x^a * (1 + x + O(x^4))
```

```python
series(exp(1/x) * (1 + x), x, 0, 2)
```
```text
= exp(1 / x) * (1 + x + O(x^3))
```

Laurent series of Gamma and zeta, Stirling's series at infinity:


```python
series(gamma(x), x, 0, 1)
```
```text
= 1 / x - EulerGamma + x * (EulerGamma^2 / 2 + zeta(2) / 2) + O(x^2)
```

```python
series(zeta(1 + x), x, 0, 1)
```
```text
= 1 / x + EulerGamma - x * stieltjesGamma(1) + O(x^2)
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
series(polygamma(0, u), u, oo, 4)
```
```text
= log(u) - 1 / (2 * u) - 1 / (12 * u^2) + 1 / (120 * u^4) + O(1 / u^5)
```

User functions expand by derivatives at the point:


```python
f = function('f', 1)
series(f(sin(x)), x, 0, 2)
```
```text
= f(0) + x * f'(0) + x^2 * f''(0) / 2 + O(x^3)
```

### Options

side=-1 expands for x < a: logarithms become log(a - x), real there (Mathematica keeps Log[1 - x]);


the default side=+1 is the principal-branch expansion for x > a.


```python
series(log(1 - x), x, 1, 2), series(log(1 - x), x, 1, 2, side=-1)
```
```text
= (I * pi + log(x - 1) + O((x - 1)^3), log(1 - x) + O((x - 1)^3))
```

```python
series(hpl(x, 0, 1), x, 1, 2, side=-1)
```
```text
= zeta(2) + (x - 1) * (1 - log(1 - x)) + (x - 1)^2 * (log(1 - x) / 2 - 1/4) + O((x - 1)^3)
```

terms=k: the first k nonzero terms, whatever their exponents


```python
series(sin(x) - x, x, 0, terms=2)
```
```text
= -x^3 / 6 + x^5 / 120 + O(x^6)
```

```python
series(x / (exp(x) - 1), x, 0, terms=4)
```
```text
= 1 - x / 2 + x^2 / 12 - x^4 / 720 + O(x^5)
```

A rational order for Puiseux series:


```python
series(sqrt(x) * (1 + x), x, 0, Fraction(3, 2))
```
```text
= sqrt(x) + x^(3/2) + O(x^2)
```

```python
series(exp(x), x, point=0, order=4)
```
```text
= 1 + x + x^2 / 2 + x^3 / 6 + x^4 / 24 + O(x^5)
```

```python
series(exp(x), x, terms=3)
```
```text
= 1 + x + x^2 / 2 + O(x^3)
```

```python
series(log(1 - x), x, point=1, order=2, side=-1)
```
```text
= log(1 - x) + O((x - 1)^3)
```

### Applications

Large-u expansion of a ratio of Gamma functions (Stirling):


```python
series(gamma(u + Fraction(1, 2)) / gamma(u), u, oo, 2)
```
```text
= sqrt(u) - 1 / (8 * sqrt(u)) + 1 / (128 * u^(3/2)) + O(1 / u^(5/2))
```

Bernoulli numbers from the generating function:


```python
from math import factorial
s = series(x / (exp(x) - 1), x, 0, 8)
[s.coefficient(k) * factorial(k) for k in range(0, 9, 2)]
```
```text
= [1, 1/6, -1/30, 1/42, -1/30]
```

### Properties and relations

Series arithmetic tracks the orders:


```python
series(exp(x), x, 0, 5) * series(cos(x), x, 0, 5)
```
```text
= 1 + x - x^3 / 3 - x^4 / 6 - x^5 / 30 + O(x^6)
```

Sums with different prefactors give a SeriesSum:


```python
series(exp(1/x) + x**a + sin(x), x, 0, 3)
```
```text
= (x^a * (1 + O(x^4))) + (exp(1 / x) * (1 + O(x^4))) + (x - x^3 / 6 + O(x^4))
```

High numeric orders use FLINT (fast and exact); the coefficients of exp(sin(x))/(1 - x) tend to exp(sin(1)):


```python
c = series(exp(sin(x)) / (1 - x), x, 0, 200).coefficient(200)
str(evaluate(c, backend='arb', digits=15)), str(evaluate(exp(sin(1)), backend='arb', digits=15))
```
```text
= ('2.31977682471585', '2.31977682471585')
```

### Possible issues

```python
# raises: expansions at -oo are not supported
series(1/x, x, -oo, 3)
```
```text
= 1 / x + O(1 / x^4)
```

```python
# raises: essential singularity of sin at infinity
series(sin(x), x, oo, 3)
```
```text
! UnsupportedDomainError: series: a trigonometric function has an essential singularity at the expansion point
```

```python
# raises: exp(log(x)^2) is not a generalized power series
series(exp(log(x)**2), x, 0, 2)
```
```text
! UnsupportedDomainError: series: exp of a power of log t is not a power series
```

### Scripts

```ws
series(sin(x) / x, x, 0, 6)
series[x -> 0](exp(x)) @ need(order(4))
series[x -> 0](sin(x))
normal(series[x -> 0](1/(1 - x)))
```
```text
1 - x^2 / 6 + x^4 / 120 - x^6 / 5040 + O(x^7)
1 + x + x^2 / 2 + x^3 / 6 + x^4 / 24 + O(x^5)
x - x^3 / 6 + x^5 / 120 + O(x^7)
x^6 + x^5 + x^4 + x^3 + x^2 + x + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `point` |  | `0` | the expansion point |
| `order` |  | `6` | ``order`` keeps the terms with exponent <= order, the meaning of Mathematica's Series[f, {x, a, n}]; at oo the expansion is in 1/x. ``terms=k`` instead returns the first k nonzero terms, however far they are. Coefficients are exact and may contain parameters and log(x); prefactors such as x^a or exp(1/x) are kept outside the series. ``side=-1`` expands at a finite point for x < point: logarithms are written log(point - x) (real there, as Mathematica's Log[1 - x] at x -> 1); the default side=+1 writes log(x - point), the principal-branch expansion for x > point. |
| `terms` | int \| None | `None` | ``order`` keeps the terms with exponent <= order, the meaning of Mathematica's Series[f, {x, a, n}]; at oo the expansion is in 1/x. ``terms=k`` instead returns the first k nonzero terms, however far they are. Coefficients are exact and may contain parameters and log(x); prefactors such as x^a or exp(1/x) are kept outside the series. ``side=-1`` expands at a finite point for x < point: logarithms are written log(point - x) (real there, as Mathematica's Log[1 - x] at x -> 1); the default side=+1 writes log(x - point), the principal-branch expansion for x > point. |
| `side` | int | `1` | ``order`` keeps the terms with exponent <= order, the meaning of Mathematica's Series[f, {x, a, n}]; at oo the expansion is in 1/x. ``terms=k`` instead returns the first k nonzero terms, however far they are. Coefficients are exact and may contain parameters and log(x); prefactors such as x^a or exp(1/x) are kept outside the series. ``side=-1`` expands at a finite point for x < point: logarithms are written log(point - x) (real there, as Mathematica's Log[1 - x] at x -> 1); the default side=+1 writes log(x - point), the principal-branch expansion for x > point. |

## Algorithms and credits

- Lazy (online) power series: every subexpression is a node that computes its coefficients on
  demand, so cancellations pull more terms instead of restarting the expansion. J. van der Hoeven,
  *Lazy multiplication of formal power series*, ISSAC 1997, [doi:10.1145/258726.258743](https://doi.org/10.1145/258726.258743);
  *Relax, but don't be too lazy*, J. Symbolic Comput. 34 (2002), [doi:10.1006/jsco.2002.0562](https://doi.org/10.1006/jsco.2002.0562).
  The online products use the plain (quadratic) convolution, not relaxed fast multiplication.
- Recurrences for exp, log and powers (g_n = (1/n) Σ ((α+1)k − n) h_k g_{n−k} for (1 + h)^α, J. C. P. Miller's
  formula) and for sin/cos through S' = C h', C' = −S h': D. E. Knuth, *The Art of Computer Programming*,
  vol. 2, §4.7 (Manipulation of power series).
- Numeric expressions at a rational point (every order): FLINT's truncated power-series
  arithmetic over ℚ (`fmpq_poly_mullow`, `fmpq_poly_inv_series`, `fmpq_poly_exp_series`,
  `fmpq_poly_log_series`, `fmpq_poly_sin_series`, `fmpq_poly_atan_series`, `fmpq_poly_pow_trunc`, …),
  quasi-linear in the order. The absolute precision of every node is tracked exactly (exact polynomials such
  as x³ keep full precision under products and inverses), so a run starts without guard terms and is
  repeated with the measured deficit only after a cancellation; anything outside this vocabulary uses the
  lazy engine. The FLINT team, *FLINT: Fast Library for Number Theory*, [flintlib.org](https://flintlib.org).

- Stirling's series log Γ(a) = (a − ½) log a − a + ½ log 2π + Σ B₂ₖ/(2k(2k−1) a^(2k−1)), the asymptotic
  series of ψ⁽ᵐ⁾ and the values ψ(n) = −γ + H_{n−1}, ψ⁽ᵐ⁾(n) = (−1)^(m+1) m! (ζ(m+1) − H_{n−1}^(m+1)):
  NIST DLMF [§5.11](https://dlmf.nist.gov/5.11), [§5.15](https://dlmf.nist.gov/5.15), [§5.4](https://dlmf.nist.gov/5.4).
  Bernoulli numbers: FLINT `arith_bernoulli_number`.
- Laurent series of ζ at s = 1 with the Stieltjes constants γₙ: DLMF [25.2.4](https://dlmf.nist.gov/25.2.E4).
  Their numerical values come from Arb's `acb_dirichlet_stieltjes`: F. Johansson, I. V. Blagouchine,
  *Computing Stieltjes constants using complex integration*, Math. Comp. 88 (2019),
  [arXiv:1804.01679](https://arxiv.org/abs/1804.01679).

## Related functions

[`Series`](Series-class.md) · [`SeriesSum`](SeriesSum.md) · [`asymptotic`](asymptotic.md) · [`inverse_series`](inverse_series.md) · [`series_weighted`](series_weighted.md) · [`limit`](limit.md) · [`EtaAlgebra.large_u`](EtaAlgebra.large_u.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
