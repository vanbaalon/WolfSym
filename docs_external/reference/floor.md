# floor

> `floor(x)`  
> the greatest integer ≤ x.
>
> `ceil(x)`  
> the least integer ≥ x.
>
> `truncate(x)`  
> x rounded towards 0 (Mathematica `IntegerPart`).
>
> `round(x)`  
> the nearest integer, ties to even: round(5/2) = 2 (as Mathematica's `Round`).
>
> `fractionalPart(x)`  
> x − truncate(x), with the sign of x.

*Module:* `wolfsymb`

## Details

- L0: exact on rational numbers; the identity on integer-valued arguments (integers, `integer=True` symbols, rounding calls and integer combinations of them), and fractionalPart of those is 0.
- `wolfsymb.round` falls back to Python's round for Python numbers and for round(x, ndigits). Mathematica `Floor`, `Ceiling`, `IntegerPart`, `Round`, `FractionalPart`; LaTeX ⌊x⌋, ⌈x⌉. Scripts: `floor`, `ceil` (`ceiling`), `truncate`, `round`, `fractionalPart`; a closed argument gives the integer (floor(pi) = 3).
- Real arguments only: a non-real number raises `UnsupportedDomainError`. Arb: a value next to a jump is decided at higher precision; a ball that stays on the jump raises `NumericalPrecisionError` (no value is guessed). `codegen.compile`: C floor/ceil/trunc/rint, NAN in, NAN out; complex code takes real input and gives NAN otherwise. Derivatives stay unevaluated derivative heads (never a zero derivative across a jump); no series.
- Mathematica: `Floor[x]`.

## Examples

### Basic examples

```python
[f(Fraction(-7, 2)) for f in (floor, ceil, truncate, round, fractionalPart)]
```
```text
= [-4, -3, -3, -4, -1/2]
```

```python
[round(Fraction(k, 2)) for k in (-3, -1, 1, 3, 5)]
```
```text
= [-2, 0, 0, 2, 2]
```

```python
n = symbol('n', integer=True)
floor(n + 1), fractionalPart(2 * n)
```
```text
= (n + 1, 0)
```

```python
evaluate(floor(1 - pi / 10**40), backend='arb', digits=10)
```
```text
= 0
```

### Possible issues

```python
# raises: a ball that stays on the jump, no value is claimed
evaluate(floor(sin(pi / 7)**2 + cos(pi / 7)**2), backend='arb')
```
```text
! NumericalPrecisionError: evaluate: could not reach 30 digits (the value may be exactly zero, singular or ill-conditioned)
```

### Scripts

```ws
floor(7/2)
ceil(7/2)
ceiling(7/2)
round(7/2)
truncate(-7/2)
fractionalPart(7/2)
```
```text
3
4
4
4
-3
1/2
```

## Algorithms and credits

- Exact values (L0): sin, cos and tan at rational multiples of π with denominator 1, 2, 3, 4 or 6;
  exp(iqπ) for integer and half-integer q; principal branches as in Mathematica (log(−1) = iπ).
- Series through the lazy engine (see `series`); high numeric orders through FLINT's `fmpq_poly_*_series`.
- Numerical values: Arb (F. Johansson, IEEE Trans. Comput. 66 (2017), [arXiv:1611.02831](https://arxiv.org/abs/1611.02831)).

## Related functions

[`series`](series.md) · [`diff`](diff.md) · [`evaluate`](evaluate.md) · [`limit`](limit.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
