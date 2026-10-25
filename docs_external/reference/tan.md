# tan

> `tan(z)`  
> the tangent function.

*Module:* `wolfsymb`

## Details

- L0: exact values at multiples of π/6 and π/4 (except the poles); tan(0) = 0; odd. Derivative 1/cos².
- Mathematica: `Tan[z]`.

## Examples

### Basic examples

```python
tan(pi/3), tan(pi/4)
```
```text
= (sqrt(3), 1)
```

```python
diff(tan(x), x)
```
```text
= 1 / cos(x)^2
```

```python
series(tan(x), x, 0, 7)
```
```text
= x + x^3 / 3 + 2 * x^5 / 15 + 17 * x^7 / 315 + O(x^8)
```

### Scope

```python
series(tan(x), x, pi/4, 2)
```
```text
= 1 + 2 * (x - pi / 4) + 2 * (x - pi / 4)^2 + O((x - pi / 4)^3)
```

### Possible issues

The poles stay symbolic:


```python
tan(pi/2)
```
```text
= tan(pi / 2)
```

### Scripts

```ws
tan(pi/4)
diff[x](tan(x))
```
```text
1
1 / cos(x)^2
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
