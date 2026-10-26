# sin

> `sin(z)`  
> the sine function.

*Module:* `wolfsymb`

## Details

- L0: exact values at rational multiples of π with denominator 1, 2, 3, 4, 6; sin(0) = 0. Odd functions take the sign out of the argument (sin(−x) → −sin(x)) by a deterministic sign convention: a sum is negative by the coefficient of its leading term, so atan(1 − x) → −atan(x − 1).
- simplify (trig.exact_values) gives the nested radicals at the denominators 5, 8, 10, 12: sin(π/12) = (√6 − √2)/4, sin(π/5) = √(10 − 2√5)/4.
- Mathematica: `Sin[z]`.

## Examples

### Basic examples

```python
sin(pi/6), sin(2*pi/3), sin(-x)
```
```text
= (1/2, sqrt(3) / 2, -sin(x))
```

```python
diff(sin(x), x)
```
```text
= cos(x)
```

```python
series(sin(x), x, 0, 7)
```
```text
= x - x^3 / 6 + x^5 / 120 - x^7 / 5040 + O(x^8)
```

### Scope

```python
series(sin(x), x, pi/6, 2)
```
```text
= 1/2 + sqrt(3) * (x - pi / 6) / 2 - (x - pi / 6)^2 / 4 + O((x - pi / 6)^3)
```

```python
evaluate(sin(1), backend='arb', digits=25)
```
```text
= 0.8414709848078965066525023
```

```python
simplify(sin(pi/12)), simplify(sin(pi/5))
```
```text
= (sqrt(2) * (sqrt(3) - 1) / 4, sqrt(10 - 2 * sqrt(5)) / 4)
```

### Possible issues

Other multiples of pi stay symbolic when built (simplify writes the denominators 5, 8, 10, 12):


```python
sin(pi/5), sin(pi/7)
```
```text
= (sin(pi / 5), sin(pi / 7))
```

```python
# raises: essential singularity at infinity
series(sin(x), x, oo, 2)
```
```text
! UnsupportedDomainError: series: a trigonometric function has an essential singularity at the expansion point
```

### Scripts

```ws
sin(pi/6)
sin(-x)
diff[x](sin(x))
```
```text
1/2
-sin(x)
cos(x)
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
