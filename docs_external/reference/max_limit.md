# max_limit

> `max_limit(f, x, a)`  
> the upper limit (lim sup) of f as x → a (a finite point, `oo` or `-oo`).

*Module:* `wolfsymb`

## Details

- The ordinary limit when it exists. Otherwise the largest cluster value of a bounded oscillation built from sin, cos, monotone functions, sums with a convergent part and products with a convergent or divergent factor: `max_limit(sin(1/x), x, 0)` is 1, `max_limit(x sin(x), x, oo)` is `oo`.
- A finite point is two-sided: the result is the larger of the one-sided values. A sum of several oscillating terms or any other expression outside this class raises UnsupportedDomainError, never a guess.
- Mathematica: `MaxLimit[f, x -> a]`.

## Examples

### Basic examples

```python
max_limit(sin(1/x), x, 0)
```
```text
= 1
```

```python
max_limit(x * sin(1/x), x, 0)
```
```text
= 0
```

```python
max_limit(2 + 3*cos(x), x, oo)
```
```text
= 5
```

### Scope

```python
max_limit(x * sin(x), x, oo)
```
```text
= oo
```

```python
max_limit(sin(sin(x)), x, oo)
```
```text
= sin(1)
```

```python
max_limit(sin(x)**2, x, oo)
```
```text
= 1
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

[`min_limit`](min_limit.md) · [`limit`](limit.md) · [`directional_limit`](directional_limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
