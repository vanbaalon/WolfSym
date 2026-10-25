# acosh

> `acosh(z)`  
> the inverse hyperbolic cosine.

*Module:* `wolfsymb`

## Details

- L0: acosh(1) = 0. Derivative (x − 1)^(−1/2) (x + 1)^(−1/2), valid on all of ℂ with principal powers.
- Mathematica: `ArcCosh[z]`.

## Examples

### Basic examples

```python
diff(acosh(x), x)
```
```text
= 1 / (sqrt(x - 1) * sqrt(x + 1))
```

```python
series(acosh(x), x, 2, 1)
```
```text
= acosh(2) + sqrt(3) * (x - 2) / 3 + O((x - 2)^2)
```

### Scope

A branch point gives a Puiseux series:


```python
series(acosh(x), x, 1, 2)
```
```text
= sqrt(2) * sqrt(x - 1) - sqrt(2) * (x - 1)^(3/2) / 12 + O((x - 1)^(5/2))
```

### Scripts

```ws
acosh(1)
diff[x](acosh(x))
```
```text
0
1 / (sqrt(x - 1) * sqrt(x + 1))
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
