# limit

> `limit(f, x, a)`  
> the two-sided limit of f as x → a.
>
> `limit(f, x, a, "+")`  
> the limit from above ("+" or "above"); "-" or "below" from below.
>
> `limit(f, x, oo)`  
> the limit as x → +∞; `-oo` for x → −∞.

*Module:* `wolfsymb`

## Details

- Returns an expression, `oo`, `-oo`, `DirectedInfinity(z)` (|f| → ∞ in the complex direction z), `zoo` (complex infinity with no known direction), `Indeterminate` (one-sided limits differ, or an oscillation persists) or `Unknown` (not decided). `Unknown` is never a guess and has no truth value.
- Works from the leading term of the lazy series of f at the point (at ∞ in 1/x; x → −∞ by x → −y); logarithmic leading terms are handled (x log x → 0). A two-sided limit compares both one-sided limits.
- In a sum whose terms tend to opposite infinities, a term with exponential growth beats any power.
- When the expansion fails (essential singularities such as sin(x) at ∞), a small sound analysis applies: bounded + (→ ±∞) gives ±∞, bounded × (→ 0) gives 0, an oscillation plus terms with finite limits has no limit (Indeterminate). Anything else is `Unknown`.
- When the series engine answers `Unknown`, Gruntz's algorithm is tried (nested `exp`/`log` such as `exp(exp(x))/exp(exp(x - exp(-x)))` → e, `log(log(x))/log(x)`, `exp(x + exp(-x)) - exp(x)`; `sin`/`cos` of a divergent argument count as bounded parameters, so `sin(x) exp(-x) x^100` → 0, and interval bounds over the parameters give `(2 + sin x) x` → ∞). Sums of exponentials with incommensurable rates (`(3^x + 5^x)^(1/x)`) are not covered. For several variables see `limit_multivariate`.
- Complex-valued functions (logarithms and powers of negative quantities, `I`, `(-1)^x`; also every limit at −∞ or from below that crosses a branch cut) are split into real and imaginary parts with the principal branches tracked: log a = log|a| + i arg a with arg a read from the eventual signs of Re a and Im a (a bounded parameter when a turns around 0). Both parts finite give the value; an infinite part gives `DirectedInfinity(z)` (or ±∞) when the direction converges, `zoo` when |f| → ∞ but the phase keeps turning (`x exp(i x)`; Mathematica says `Indeterminate`). A finite oscillation on one argument (`exp(i x)`, `sin(x + 1) - sin(x - 1)`) and an unbounded one of both signs (`x sin x`) are proved to have no limit: `Indeterminate`.
- Mathematica: `Limit[f, x -> a]`, `Direction -> "FromAbove"` is "+", `"FromBelow"` is "-"; the integers `-1` (from above) and `1` (from below), `"Reals"`, `"Complexes"` and complex rays are accepted too (see `directional_limit`). A pole of odd order gives `Indeterminate` (the one-sided limits ±∞ differ), as Mathematica's default real two-sided `Limit`.
- Sums over roots (`rootSum(p, c(t) log S(t, x), t)`, from antiderivatives of rational functions) are taken termwise over the roots (wolfsymb.calculus): at ±∞ the finite part Σ c(r) log(lc(r)) plus the log|x| part combined with the rest of f (log(x − t) at −∞ takes the branch iπ (1 − 2[Im t > 0]), written with sign(im(t)) or unitStep); at a finite point each rootSum continuous there is replaced by its value. Differentiation is not needed and no root is computed.

## Examples

### Basic examples

```python
limit(sin(x) / x, x, 0)
```
```text
= 1
```

```python
limit((1 + 1/x)**x, x, oo)
```
```text
= exp(1)
```

```python
limit((x**2 - 1)/(x - 1), x, 1)
```
```text
= 2
```

### Scope

```python
limit(x * log(x), x, 0, '+')
```
```text
= 0
```

```python
limit(x**x, x, 0, '+')
```
```text
= 1
```

```python
limit(log(x)/x, x, oo)
```
```text
= 0
```

```python
limit(x * exp(x), x, -oo)
```
```text
= 0
```

```python
limit(sin(a * x) / x, x, 0)
```
```text
= a
```

Bounded and oscillating terms:


```python
limit(x * sin(1/x), x, 0)
```
```text
= 0
```

```python
limit(exp(-x) * sin(x), x, oo)
```
```text
= 0
```

```python
limit(sin(x) + x, x, oo)
```
```text
= oo
```

### Options

```python
limit(1/x, x, 0, '+'), limit(1/x, x, 0, '-'), limit(1/x, x, 0)
```
```text
= (oo, -oo, Indeterminate)
```

```python
limit(exp(1/x), x, 0, '+'), limit(exp(1/x), x, 0, '-')
```
```text
= (oo, 0)
```

```python
limit(1/x, x, 0, direction='+')
```
```text
= oo
```

```python
limit(1/x, x, 0, direction='-')
```
```text
= -oo
```

### Properties and relations

Exponential growth beats any power:


```python
limit(exp(x) - x**10, x, oo)
```
```text
= oo
```

Complex directions:


```python
limit(I / x**2, x, 0)
```
```text
= DirectedInfinity(I)
```

```python
limit(I * x, x, oo)
```
```text
= DirectedInfinity(I)
```

### Possible issues

Oscillation without a limit:


```python
limit(sin(x), x, oo)
```
```text
= Indeterminate
```

Undecided cases are Unknown, never a guess:


```python
limit(x**a, x, 0)
```
```text
= Unknown
```

```python
limit(sin(x) + sin(2*x), x, oo)
```
```text
= Unknown
```

### Nested exponentials (Gruntz)

```python
limit(exp(exp(x)) / exp(exp(x - exp(-x))), x, oo)
```
```text
= exp(1)
```

```python
limit(log(log(x)) / log(x), x, oo)
```
```text
= 0
```

```python
limit(exp(x + exp(-x)) - exp(x), x, oo)
```
```text
= 1
```

```python
limit(x**3 * exp(-x) * sin(x), x, oo)
```
```text
= 0
```

### Sums over roots

```python
F = integrate(1/(x**4 + x + 1), x)
limit(F, x, oo), limit(F, x, -oo), limit(F, x, 1)
```
```text
= (0, rootSum(t^4 + t + 1, -I * pi * sign(im(t)) / (4 * t^3 + 1), t), rootSum(t^4 + t + 1, log(1 - t) / (4 * t^3 + 1), t))
```

### Complex values (branches)

```python
limit(exp(x*log(x + 1) - x)**(1/x) / x, x, -oo)
```
```text
= -exp(-1)
```

```python
limit((2*x + I)**rational(1, 3), x, -oo)
```
```text
= DirectedInfinity(1/2 * I * sqrt(3) + 1/2)
```

```python
limit(x * exp(I*x), x, oo), limit(exp(I*x), x, oo)
```
```text
= (zoo, Indeterminate)
```

```python
limit(x**log(x), x, 0, '-')
```
```text
= zoo
```

### Scripts

```ws
limit(sin(3 x)/x, x, 0)
limit(x exp(-x), x, oo)
limit(1/x, x, 0, "+")
```
```text
3
0
oo
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `direction` | str | `'both'` | ``direction``: "both" (default), "+" (from above) or "-" (from below). Returns an expression, oo, -oo, zoo (complex infinity), Indeterminate (one-sided limits differ) or Unknown (not decided). Mathematica's Direction vocabulary is also accepted (see ``limits_c6``): "FromAbove" and -1 (through larger values), "FromBelow" and 1 (through smaller values), "Reals", "Complexes", or a complex number d for the ray x = point - d s (``direction=-1j``: from the upper half plane). |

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

- Gruntz's algorithm (MRV set, rewriting in w = exp(−A), recursion on the leading coefficient): D. Gruntz, *On computing limits in a symbolic
  manipulation system*, PhD thesis, ETH Zurich (1996); multiseries view: B. Salvy and J. Shackell, *Symbolic asymptotics: multiseries of
  inverse functions*, J. Symbolic Comput. 27 (1999); termination: J. van der Hoeven, *Transseries and real differential algebra*, LNM 1888 (2006).

- Complex values: real and imaginary parts with the principal branches of log, powers and atan (NIST DLMF §4.2, §4.23), each part by
  Gruntz's algorithm; oscillations as bounded parameters (Gruntz 1996, §3.5) with interval bounds (R. E. Moore, *Interval Analysis*, 1966).

## Related functions

[`series`](series.md) · [`asymptotic`](asymptotic.md) · [`limit_multivariate`](limit_multivariate.md) · [`DirectedInfinity`](DirectedInfinity.md) · [`oo`](oo.md) · [`zoo`](zoo.md) · [`Indeterminate`](Indeterminate.md) · [`Unknown`](Unknown.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
