# series_weighted

> `series_weighted(f, {x: w1, y: w2, ...}, n)`  
> the multivariate expansion of f keeping the terms of total weight ≤ n.
>
> `series_weighted(f, weights, n, points={x: a, u: oo})`  
> expands each variable at its point (0 by default; at `oo`, 1/u carries the weight).

*Module:* `wolfsymb`

## Details

- Weights are positive rationals. The result is a `GradedSeries`: homogeneous parts listed by weight.
- Computed through a grading variable: x → a + t^w (x − a), or x → x t^(−w) at ∞, then a single-variable expansion in t (in s = t^(1/D) for D the lcm of the weight denominators).
- A part of weight k collects all terms of that weight; a combination of weight 0 (such as g²u with g of weight ½ and u at ∞) is kept resummed inside the parts.
- Mathematica: `Series[f /. {x -> t^w1 x, ...}, {t, 0, n}] /. t -> 1`.

## Definition

With weights $w_i$, $f(x) = \sum_{k \le n} f_k(x) + O(\text{weight} > n)$ where $f_k(\lambda^{w_1}x_1, \ldots) = \lambda^k f_k(x_1, \ldots)$.

## Examples

### Basic examples

```python
series_weighted(exp(x + y), {x: 1, y: 2}, 3)
```
```text
= [1] + [x] + [x^2 / 2 + y] + [x^3 / 6 + x * y] + O(weight > 3)
```

```python
series_weighted(1/(1 - x - y**2), {x: 1, y: Fraction(1, 2)}, 1)
```
```text
= [1] + [y^2 + x] + O(weight > 1)
```

### Options

u expanded at infinity: t^2 counts like 1/u


```python
series_weighted(exp(t**2 + 1/u), {t: Fraction(1, 2), u: 1}, 2, points={u: oo})
```
```text
= [1] + [(t^2 * u + 1) / u] + [(t^4 * u^2 / 2 + t^2 * u + 1/2) / u^2] + O(weight > 2)
```

```python
series_weighted(exp(x + y), {x: 1, y: 1}, order=2)
```
```text
= [1] + [x + y] + [x^2 / 2 + x * y + y^2 / 2] + O(weight > 2)
```

### Properties and relations

Equal weights reproduce the total-degree truncation:


```python
series_weighted(1/(1 - x - y), {x: 1, y: 1}, 2).truncate()
```
```text
= x^2 + 2 * x * y + y^2 + x + y + 1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` |  | `2` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |
| `points` | Mapping \| None | `None` | ``weights`` maps variables to positive rational weights; ``points`` gives each variable's expansion point (0 by default, ``oo`` to expand in 1/x). For example ``series_weighted(f, {g: Fraction(1, 2), u: 1}, 3, points={u: oo})`` counts g^2 like 1/u. |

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

[`GradedSeries`](GradedSeries.md) · [`series`](series.md) · [`QuotientRing.series`](QuotientRing.series.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
