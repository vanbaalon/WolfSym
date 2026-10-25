# sqrt

> `sqrt(z)`  
> the principal square root z^(1/2) (a power, not a function head).

*Module:* `wolfsymb`

## Details

- `sqrt(z)` is `z**rational(1, 2)`: the L0 radical rules apply (sqrt(12) → 2 sqrt(3), sqrt(−1) → I), and (x²)^(1/2) is never simplified to x.
- Series of fractional powers are Puiseux series.
- Mathematica: `Sqrt[z]`.

## Examples

### Basic examples

```python
sqrt(12), sqrt(-1), sqrt(x)**2, sqrt(x**2)
```
```text
= (2 * sqrt(3), I, x, sqrt(x^2))
```

```python
diff(sqrt(x), x)
```
```text
= 1 / (2 * sqrt(x))
```

```python
series(sqrt(1 + x), x, 0, 3)
```
```text
= 1 + x / 2 - x^2 / 8 + x^3 / 16 + O(x^4)
```

### Scope

```python
series(sqrt(u**2 + 1), u, oo, 3)
```
```text
= u + 1 / (2 * u) - 1 / (8 * u^3) + O(1 / u^4)
```

```python
series(sqrt(x + x**2), x, 0, 3)
```
```text
= sqrt(x) + x^(3/2) / 2 - x^(5/2) / 8 + O(x^(7/2))
```

### Scripts

```ws
sqrt(12)
sqrt(-1)
diff[x](sqrt(x))
```
```text
2 * sqrt(3)
I
1 / (2 * sqrt(x))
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
