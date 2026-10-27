# directional_limit

> `directional_limit(f, x, a, direction)`  
> the limit of f as x → a with Mathematica's `Direction` vocabulary.

*Module:* `wolfsymb`

## Details

- `direction`: `"FromAbove"` or `-1` (x → a through larger values, Mathematica's convention), `"FromBelow"` or `1`, `"Reals"` (both real sides, which must agree), `"Complexes"`, or a complex number d: the ray x = a − d s, s → 0+. `limit(f, x, a, direction)` accepts the same values.
- On a ray the engine takes principal branches, so `log(x)` at x → −1 with d = −i (approach from the upper half plane) is iπ and with d = i it is −iπ.
- `"Complexes"` samples eight rays: it returns the common value, `zoo` when every ray diverges, `Indeterminate` otherwise. It is not a proof for functions that are not meromorphic at the point.

## Examples

### Basic examples

```python
directional_limit(1/x, x, 0, 'FromAbove'), directional_limit(1/x, x, 0, 'FromBelow')
```
```text
= (oo, -oo)
```

```python
directional_limit(1/x, x, 0, -1), directional_limit(1/x, x, 0, 1)
```
```text
= (oo, -oo)
```

### Scope

```python
directional_limit(log(x), x, -1, -I), directional_limit(log(x), x, -1, I)
```
```text
= (I * pi, -I * pi)
```

```python
directional_limit(1/x, x, 0, 'Complexes')
```
```text
= zoo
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

[`limit`](limit.md) · [`max_limit`](max_limit.md) · [`min_limit`](min_limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
