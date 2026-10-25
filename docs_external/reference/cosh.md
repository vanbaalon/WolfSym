# cosh

> `cosh(z)`  
> the hyperbolic cosine.

*Module:* `wolfsymb`

## Details

- L0: cosh(0) = 1, even.
- Mathematica: `Cosh[z]`.

## Examples

### Basic examples

```python
cosh(-2), diff(cosh(x), x)
```
```text
= (cosh(2), sinh(x))
```

```python
series(cosh(x), x, 0, 4)
```
```text
= 1 + x^2 / 2 + x^4 / 24 + O(x^5)
```

### Scripts

```ws
cosh(0)
diff[x](cosh(x))
```
```text
1
sinh(x)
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
