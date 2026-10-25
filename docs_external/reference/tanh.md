# tanh

> `tanh(z)`  
> the hyperbolic tangent.

*Module:* `wolfsymb`

## Details

- L0: tanh(0) = 0, odd. Derivative 1/cosh².
- Mathematica: `Tanh[z]`.

## Examples

### Basic examples

```python
diff(tanh(x), x)
```
```text
= 1 / cosh(x)^2
```

```python
series(tanh(x), x, 0, 5)
```
```text
= x - x^3 / 3 + 2 * x^5 / 15 + O(x^6)
```

### Scripts

```ws
tanh(0)
diff[x](tanh(x))
```
```text
0
1 / cosh(x)^2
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
