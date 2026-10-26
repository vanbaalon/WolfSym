# asin

> `asin(z)`  
> the inverse sine (principal branch).

*Module:* `wolfsymb`

## Details

- L0: asin(0) = 0, odd; asin(1/2) = π/6, asin(√2/2) = π/4, asin(√3/2) = π/3, asin(1) = π/2. simplify: the nested radicals of sin(π/5), sin(π/8), ... (asin((√5 − 1)/4) = π/10). Series as the integral of a'/(1 − a²)^(1/2).
- Mathematica: `ArcSin[z]`.

## Examples

### Basic examples

```python
diff(asin(x), x)
```
```text
= 1 / sqrt(1 - x^2)
```

```python
series(asin(x), x, 0, 5)
```
```text
= x + x^3 / 6 + 3 * x^5 / 40 + O(x^6)
```

### Properties and relations

```python
inverse_series(series(sin(x), x, 0, 7)) - series(asin(x), x, 0, 7)
```
```text
= O(x^8)
```

### Scripts

```ws
asin(0)
diff[x](asin(x))
```
```text
0
1 / sqrt(1 - x^2)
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
