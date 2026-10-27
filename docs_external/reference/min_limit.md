# min_limit

> `min_limit(f, x, a)`  
> the lower limit (lim inf) of f as x → a; see `max_limit`.

*Module:* `wolfsymb`

## Details

- Mathematica: `MinLimit[f, x -> a]`.

## Examples

### Basic examples

```python
min_limit(sin(1/x), x, 0)
```
```text
= -1
```

```python
min_limit(sin(x)**2, x, oo)
```
```text
= 0
```

```python
min_limit(x * sin(x), x, oo)
```
```text
= -oo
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

## Related functions

[`max_limit`](max_limit.md) · [`limit`](limit.md) · [`directional_limit`](directional_limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
