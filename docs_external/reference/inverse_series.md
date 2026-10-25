# inverse_series

> `inverse_series(s)`  
> the series of the inverse function, in the same variable (Mathematica's `InverseSeries[s]`).
>
> `inverse_series(s, y)`  
> the inverse as a series in y at y = b₀.

*Module:* `wolfsymb`

## Details

- For s = b₀ + b₁(x − a) + b₂(x − a)² + … + O((x − a)ᴺ) with b₁ ≠ 0, returns x = a + (y − b₀)/b₁ + … + O((y − b₀)ᴺ).
- Needs a Taylor series at a finite point: no prefactor, no negative or fractional exponents, at least the linear term.
- Rational coefficients: FLINT's `fmpq_poly_revert_series`. Symbolic coefficients: the fixed point g = (y − Σ_{k≥2} b_k g^k)/b₁, one more order per round.

## Definition

If $y = s(x) = b_0 + b_1 (x-a) + \dots$ with $b_1 \ne 0$, the inverse series $x = s^{-1}(y)$ satisfies $s(s^{-1}(y)) = y + O((y-b_0)^N)$.

## Examples

### Basic examples

```python
inverse_series(series(sin(x), x, 0, 7))
```
```text
= x + x^3 / 6 + 3 * x^5 / 40 + 5 * x^7 / 112 + O(x^8)
```

```python
inverse_series(series(x * exp(x), x, 0, 5), y)
```
```text
= y - y^2 + 3 * y^3 / 2 - 8 * y^4 / 3 + 125 * y^5 / 24 + O(y^6)
```

### Scope

Symbolic coefficients:


```python
inverse_series(series(x + a * x**2, x, 0, 4))
```
```text
= x - a * x^2 + 2 * a^2 * x^3 - 5 * a^3 * x^4 + O(x^5)
```

Expansion at another point:


```python
inverse_series(series(exp(x), x, 0, 3), y)
```
```text
= y - 1 - (y - 1)^2 / 2 + (y - 1)^3 / 3 + O((y - 1)^4)
```

### Options

```python
inverse_series(series(sin(x), x, 0, 5), var=y)
```
```text
= y + y^3 / 6 + 3 * y^5 / 40 + O(y^6)
```

### Applications

Lambert W: the inverse of x e^x; coefficients (-n)^(n-1)/n!


```python
inverse_series(series(x * exp(x), x, 0, 6), y).terms()
```
```text
= [(Fraction(1, 1), 1), (Fraction(2, 1), -1), (Fraction(3, 1), 3/2), (Fraction(4, 1), -8/3), (Fraction(5, 1), 125/24), (Fraction(6, 1), -54/5)]
```

### Properties and relations

```python
s = series(tan(x), x, 0, 7)
inverse_series(s) - series(atan(x), x, 0, 7)
```
```text
= O(x^8)
```

### Possible issues

```python
# raises: the linear coefficient vanishes
inverse_series(series(x**2, x, 0, 4))
```
```text
! UnsupportedDomainError: inverse series: the linear coefficient vanishes (no inverse series)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `var` | Expr \| None | `None` | with b1 != 0, x as a series in ``var`` (default the same variable) at b0. |

## Algorithms and credits

- Power series reversion: FLINT `fmpq_poly_revert_series` (in FLINT 3 through `gr_poly_revert_series`,
  which chooses fast Lagrange inversion or Newton iteration). R. P. Brent, H. T. Kung, *Fast algorithms
  for manipulating formal power series*, J. ACM 25 (1978), [doi:10.1145/322092.322099](https://doi.org/10.1145/322092.322099).
- Symbolic coefficients: fixed-point iteration through the lazy series engine (one order per round).

## Related functions

[`Series.inverse`](Series.inverse.md) · [`series`](series.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
