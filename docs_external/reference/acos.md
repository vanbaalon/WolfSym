# acos

> `acos(z)`  
> the inverse cosine (principal branch).

*Module:* `wolfsymb`

## Details

- L0: acos(1) = 0, and acos(v) = π/2 − asin(v) at the values of asin folded at construction (acos(0) = π/2, acos(−1/2) = 2π/3). Series as π/2 − asin.
- Mathematica: `ArcCos[z]`.

## Examples

### Basic examples

```python
diff(acos(x), x)
```
```text
= -1 / sqrt(1 - x^2)
```

```python
series(acos(x), x, 0, 3)
```
```text
= pi / 2 - x - x^3 / 6 + O(x^4)
```

### Properties and relations

```python
acos(0), acos(Fraction(-1, 2)), acos(sqrt(3)/2)
```
```text
= (pi / 2, 2 * pi / 3, pi / 6)
```

### Scripts

```ws
acos(1)
diff[x](acos(x))
```
```text
0
-1 / sqrt(1 - x^2)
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
