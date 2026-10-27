# Series

> `Series`  
> a truncated series: prefactor · Σ c_k t^(k/den) + O(t^(end/den)), returned by `series`.

*Module:* `wolfsymb`

## Details

- The class is `wolfsymb.Series` (`isinstance(s, Series)`).
- Properties: `var`, `point` (None at infinity), `at_infinity`, `prefactor` (1 when there is none), `den` (exponents are k/den), `valuation` (first exponent with a nonzero coefficient, as a Fraction) and `remainder_exponent` (the exponent of the O-term).
- Methods: `coefficient`, `terms`, `truncate` / `normal`, `diff`, `inverse`, `map_coefficients`, `to_text`.
- Arithmetic `+ − * / **` (integer powers) with another series at the same point, or with an expression (expanded like the series); the result's order is the one the operands determine, as in Mathematica's `SeriesData` arithmetic.
- Printed with an O-term; `to_text('mathematica')` gives `SeriesData[...]`, `_repr_latex_` renders in notebooks.

## Definition

A series of $f$ at $x = a$ (or $x \to +\infty$) is

$$f = P(x)\Big(\sum_{k=k_0}^{N-1} c_k\, t^{k/d}\Big) + O\big(t^{N/d}\big),\qquad t = x - a \ \ (t = 1/x \text{ at } \infty),$$

with exact coefficients $c_k$ (which may contain parameters, constants such as $\log 2$, $\zeta(3)$,
$\gamma_E$, and $\log x$), an exponent denominator $d$ (Puiseux series) and a non-analytic prefactor
$P$ ($x^\alpha$ for symbolic $\alpha$, $\exp$ of a principal part, or 1).

## Examples

### Basic examples

```python
s = series(atan(x), x, 0, 7)
isinstance(s, Series), s
```
```text
= (True, x - x^3 / 3 + x^5 / 5 - x^7 / 7 + O(x^8))
```

```python
s.valuation, s.remainder_exponent, s.den, s.prefactor
```
```text
= (Fraction(1, 1), Fraction(8, 1), 1, 1)
```

```python
series(sqrt(x), x, 0, 2).den
```
```text
= 2
```

### Scope

Arithmetic between series at the same point:


```python
e, c = series(exp(x), x, 0, 5), series(cos(x), x, 0, 5)
e / c
```
```text
= 1 + x + x^2 + 2 * x^3 / 3 + x^4 / 2 + 3 * x^5 / 10 + O(x^6)
```

```python
1 / c
```
```text
= 1 + x^2 / 2 + 5 * x^4 / 24 + O(x^6)
```

```python
e**2 - 1
```
```text
= 2 * x + 2 * x^2 + 4 * x^3 / 3 + 2 * x^4 / 3 + 4 * x^5 / 15 + O(x^6)
```

```python
s = series(log(1 + u), u, oo, 3)
s.point, s.at_infinity, s
```
```text
= (None, True, log(u) + 1 / u - 1 / (2 * u^2) + 1 / (3 * u^3) + O(1 / u^4))
```

### Properties and relations

The order of a product follows the valuations, as in Mathematica:


```python
series(sin(x), x, 0, 5) * series(1/x, x, 0, 5)
```
```text
= 1 - x^2 / 6 + x^4 / 120 + O(x^5)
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

[`series`](series.md) · [`Series.coefficient`](Series.coefficient.md) · [`Series.terms`](Series.terms.md) · [`Series.truncate`](Series.truncate.md) · [`Series.inverse`](Series.inverse.md) · [`SeriesSum`](SeriesSum.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
