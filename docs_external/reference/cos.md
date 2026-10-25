# cos

> `cos(z)`  
> the cosine function.

*Module:* `wolfsymb`

## Details

- L0: exact values at rational multiples of π with denominator 1, 2, 3, 4, 6; cos(0) = 1; cos(−u) → cos(u) (even).
- Mathematica: `Cos[z]`.

## Examples

### Basic examples

```python
cos(pi/4), cos(5*pi/6), cos(-x)
```
```text
= (sqrt(2) / 2, -sqrt(3) / 2, cos(x))
```

```python
diff(cos(x), x)
```
```text
= -sin(x)
```

```python
series(cos(x), x, 0, 6)
```
```text
= 1 - x^2 / 2 + x^4 / 24 - x^6 / 720 + O(x^7)
```

### Scope

```python
series(1/cos(x), x, 0, 6)
```
```text
= 1 + x^2 / 2 + 5 * x^4 / 24 + 61 * x^6 / 720 + O(x^7)
```

```python
evaluate(cos(1), backend='arb', digits=25)
```
```text
= 0.5403023058681397174009366
```

### Scripts

```ws
cos(pi/3)
cos(-x)
diff[x](cos(x))
```
```text
1/2
cos(x)
-sin(x)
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
