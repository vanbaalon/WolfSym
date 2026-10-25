# sinh

> `sinh(z)`  
> the hyperbolic sine.

*Module:* `wolfsymb`

## Details

- L0: sinh(0) = 0, odd. In `series`, sinh(log x) goes through exp (it grows like a power).
- Mathematica: `Sinh[z]`.

## Examples

### Basic examples

```python
sinh(-x), diff(sinh(x), x)
```
```text
= (-sinh(x), cosh(x))
```

```python
series(sinh(x) / x, x, 0, 4)
```
```text
= 1 + x^2 / 6 + x^4 / 120 + O(x^5)
```

### Scope

```python
series(sinh(log(x)), x, 0, 2)
```
```text
= -1 / (2 * x) + x / 2 + O(x^3)
```

### Scripts

```ws
sinh(0)
diff[x](sinh(x))
```
```text
0
cosh(x)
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
