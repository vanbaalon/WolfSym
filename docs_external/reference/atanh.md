# atanh

> `atanh(z)`  
> the inverse hyperbolic tangent.

*Module:* `wolfsymb`

## Details

- L0: atanh(0) = 0, odd.
- Mathematica: `ArcTanh[z]`.

## Examples

### Basic examples

```python
diff(atanh(x), x)
```
```text
= 1 / (1 - x^2)
```

```python
series(atanh(x), x, 0, 5)
```
```text
= x + x^3 / 3 + x^5 / 5 + O(x^6)
```

### Scripts

```ws
atanh(0)
diff[x](atanh(x))
```
```text
0
1 / (1 - x^2)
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
