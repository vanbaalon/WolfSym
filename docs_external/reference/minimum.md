# minimum

> `minimum(a1, ..., an), wolfsymb.min(...)`  
> the least of real values.
>
> `maximum(a1, ..., an), wolfsymb.max(...)`  
> the greatest.
>
> `clamp(x, lo, hi)`  
> min(max(x, lo), hi), as Mathematica's `Clip[x, {lo, hi}]`.

*Module:* `wolfsymb`

## Details

- L0: nested calls flattened, numbers reduced to the extreme one, duplicates dropped, canonical order. `wolfsymb.min` / `wolfsymb.max` fall back to Python's min/max when no argument is an expression (iterables, key=, default=).
- Derivative: piecewise, min(a, b)′ = piecewise(a′, a ≤ b, b′) (undefined where the arguments meet with different slopes). Arb: arb_min/arb_max. Generated C propagates NAN (C's fmin/fmax alone would drop it). Mathematica `Min`, `Max`, `Clip[x, {lo, hi}]`; scripts `min`, `max`, `clamp`, `clip`.
- Mathematica: `Min[a, b, ...]`.

## Examples

### Basic examples

```python
x, y = symbol('x', real=True), symbol('y', real=True)
min(3, x, Fraction(1, 2), min(y, x))
```
```text
= min(1/2, x, y)
```

```python
clamp(x, 0, 1)
```
```text
= min(1, max(0, x))
```

```python
diff(max(x**2, x), x)
```
```text
= piecewise(1, x^2 <= x, 2 * x)
```

```python
to_mathematica(clamp(x, 0, 1))
```
```text
= Min[1, Max[0, x]]
```

### Scripts

```ws
min(3, 1, 2)
max(3, 1, 2)
```
```text
1
3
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
