# derivatives_at

> `derivatives_at(f, x, a, n)`  
> [f(a), f'(a), …, f⁽ⁿ⁾(a)] from one Taylor expansion at a.

*Module:* `wolfsymb`

## Details

- Computes `series(f, x, a, n)` and multiplies the k-th coefficient by k! (Taylor mode): no symbolic derivative is built.
- Raises `UnsupportedDomainError` when the expansion has a prefactor or negative powers (the function is not analytic at a).

## Examples

### Basic examples

```python
derivatives_at(exp(sin(x)), x, 0, 5)
```
```text
= [1, 1, 1, 0, -3, -8]
```

```python
derivatives_at(atan(x), x, 1, 3)
```
```text
= [pi / 4, 1/2, -1/2, 1/2]
```

### Scope

```python
derivatives_at(gamma(x), x, 1, 2)
```
```text
= [1, -EulerGamma, 2 * (EulerGamma^2 / 2 + zeta(2) / 2)]
```

### Properties and relations

```python
[diff(atan(x), x, k) for k in range(1, 4)]
```
```text
= [1 / (x^2 + 1), -2 * x / (x^2 + 1)^2, 8 * x^2 / (x^2 + 1)^3 - 2 / (x^2 + 1)^2]
```

### Possible issues

```python
# raises: a pole is not analytic
derivatives_at(1/x, x, 0, 2)
```
```text
! UnsupportedDomainError: the function is not analytic at the point (branch point or log terms)
```

```python
# raises: a branch point (Puiseux or logarithmic terms) is not analytic either
derivatives_at(sqrt(x), x, 0, 2)
```
```text
! UnsupportedDomainError: the function is not analytic at the point (branch point or log terms)
```

## Algorithms and credits

- Automatic differentiation (forward and reverse mode, Taylor propagation): A. Griewank,
  A. Walther, *Evaluating Derivatives: Principles and Techniques of Algorithmic Differentiation*,
  2nd ed., SIAM (2008), [doi:10.1137/1.9780898717761](https://doi.org/10.1137/1.9780898717761).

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

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`Series.coefficient`](Series.coefficient.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
