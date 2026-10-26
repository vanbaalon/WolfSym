# atan

> `atan(z)`  
> the inverse tangent (principal branch).

*Module:* `wolfsymb`

## Details

- L0: atan(0) = 0, odd (atan(1 − x) → −atan(x − 1)); atan(1) = π/4, atan(√3) = π/3, atan(√3/3) = π/6 (a structural match on canonical radicals: cheap and terminating, so an L0 rule). simplify gives the values at the tangents of multiples of π/8, π/10, π/12 (atan(2 − √3) = π/12). At a singular argument, series use atan(a) = ±π/2 − atan(1/a).
- Mathematica: `ArcTan[z]`.

## Examples

### Basic examples

```python
atan(1 - x)
```
```text
= -atan(x - 1)
```

```python
atan(1), atan(sqrt(3)), simplify(atan(2 - sqrt(3)))
```
```text
= (pi / 4, pi / 3, pi / 12)
```

```python
diff(atan(x), x)
```
```text
= 1 / (x^2 + 1)
```

```python
series(atan(x), x, 0, 7)
```
```text
= x - x^3 / 3 + x^5 / 5 - x^7 / 7 + O(x^8)
```

### Scope

```python
series(atan(x), x, oo, 3)
```
```text
= pi / 2 - 1 / x + 1 / (3 * x^3) + O(1 / x^4)
```

```python
evaluate(4*atan(1), backend='arb', digits=25)
```
```text
= 3.141592653589793238462643
```

### Scripts

```ws
atan(1 - x)
atan(0)
diff[x](atan(x))
```
```text
-atan(x - 1)
0
1 / (x^2 + 1)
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
