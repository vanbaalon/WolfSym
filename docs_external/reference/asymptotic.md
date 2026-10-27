# asymptotic

> `asymptotic(f, x)`  
> the leading term of f as x → +∞ (an expression).
>
> `asymptotic(f, x, a, n)`  
> the first n nonzero terms at x = a (`oo`, `-oo` or a finite point approached from above).

*Module:* `wolfsymb`

## Details

- Power-log expansions come from `series(f, x, a, terms=n).truncate()`: prefactors are kept (Stirling's formula for Γ). When the series engine cannot expand f (nested exponentials and logarithms such as `exp(x + exp(-x))`, `log(log(x))/x`), the terms are computed one at a time by Gruntz's algorithm in the exp-log scale and subtracted; an oscillating factor that does not decay raises UnsupportedDomainError.
- Mathematica: `Asymptotic[f, x -> a]` (leading term), `SeriesTermGoal -> n`.

## Examples

### Basic examples

```python
asymptotic(gamma(u), u)
```
```text
= exp(u * (log(u) - 1)) * sqrt(2 * pi) / sqrt(u)
```

```python
asymptotic(x * sin(1/x), x, oo, 3)
```
```text
= 1 / (120 * x^4) - 1 / (6 * x^2) + 1
```

### Scope

```python
asymptotic(polygamma(0, u), u, oo, 3)
```
```text
= log(u) - 1 / (2 * u) - 1 / (12 * u^2)
```

```python
asymptotic(sin(x) - x, x, 0)
```
```text
= -x^3 / 6
```

```python
asymptotic(gamma(u + a) / gamma(u + b), u)
```
```text
= u^(a - b)
```

### Options

```python
asymptotic(gamma(u), u, point=oo, terms=2)
```
```text
= exp(u * (log(u) - 1)) * (sqrt(2 * pi) / sqrt(u) + sqrt(2 * pi) / (12 * u^(3/2)))
```

### Nested exponentials

```python
asymptotic(exp(x + exp(-x)), x, oo, 3)
```
```text
= exp(x) + exp(-x) / 2 + 1
```

```python
asymptotic(log(1 + exp(x)), x, oo, 3)
```
```text
= x - exp(-2 * x) / 2 + exp(-x)
```

```python
asymptotic(exp(exp(x)) / exp(exp(x - exp(-x))), x, oo, 2)
```
```text
= exp(1) - exp(1 - x) / 2
```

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

- Gruntz's algorithm (MRV set, rewriting in w = exp(−A), recursion on the leading coefficient): D. Gruntz, *On computing limits in a symbolic
  manipulation system*, PhD thesis, ETH Zurich (1996); multiseries view: B. Salvy and J. Shackell, *Symbolic asymptotics: multiseries of
  inverse functions*, J. Symbolic Comput. 27 (1999); termination: J. van der Hoeven, *Transseries and real differential algebra*, LNM 1888 (2006).

## Related functions

[`series`](series.md) · [`limit`](limit.md) · [`Series.truncate`](Series.truncate.md) · [`asymptotic_solve`](asymptotic_solve.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
