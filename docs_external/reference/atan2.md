# atan2

> `atan2(y, x)`  
> the angle of the point (x, y) in (−π, π], for real x, y; y first, as C's atan2.

*Module:* `wolfsymb`

## Details

- Mathematica's `ArcTan[x, y]` takes x first: `to_mathematica` and `from_mathematica` swap the arguments.
- L0: exact for real numbers on the axes and diagonals, otherwise atan(y/x) plus or minus π by quadrant. atan2(0, x) = π for x < 0 (the cut is reached from above).
- atan2(0, 0) is undefined: it stays symbolic, evaluation raises `UndefinedValueError`, generated code gives NAN (C's own atan2(0, 0) = 0 is not used). Complex arguments are unsupported numerically.
- Partial derivatives: ∂_y = x/(x² + y²), ∂_x = −y/(x² + y²).
- Numerically: Arb (`acb_get_real`, `acb_get_imag`, `acb_conj`, `acb_abs`, `acb_arg`, `arb_atan2`); `codegen.compile` real code (re(x) = x, im(x) = 0, `fabs`, `atan2`) and complex code (`creal`, `cimag`, `conj`, `cabs`, `carg`). C keeps signed zeros (carg(−1 − 0i) = −π); the exact kernel has none.
- Mathematica: `ArcTan[x, y]`.

## Examples

### Basic examples

```python
atan2(1, -1), atan2(-1, -1), atan2(0, -2), atan2(2, 1)
```
```text
= (3 * pi / 4, -3 * pi / 4, pi, atan(2))
```

```python
to_mathematica(atan2(u, t))
```
```text
= ArcTan[t, u]
```

```python
x = symbol('x', real=True)
diff(atan2(x**2, x), x)
```
```text
= x^2 / (x^4 + x^2)
```

### Possible issues

atan2(0, 0) is undefined:


```python
atan2(0, 0)
```
```text
= atan2(0, 0)
```

### Scripts

```ws
atan2(1, 1)
atan2(0, -1)
```
```text
pi / 4
pi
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
