# discontinuities

> `discontinuities(e, x)`  
> predicates that hold where e may jump or have a kink in the real variable x.

*Module:* `wolfsymb`

## Details

- floor/ceil/truncate/fractionalPart(f) give eq(fractionalPart(f), 0); round(f) gives eq(fractionalPart(f + 1/2), 0); sign and unitStep give eq(f, 0); min/max give eq(a, b) for each pair; predicates (piecewise conditions) give the boundary eq(a, b). Only parts depending on x are listed.
- A superset: a listed place need not be a jump. Meant for graphics to split curves, not as a proof.

## Examples

### Basic examples

```python
x, y = symbol('x', real=True), symbol('y', real=True)
discontinuities(floor(2 * x) + max(x, y) + piecewise([(1, lt(x, 0))], default=0), x)
```
```text
= [eq(0, x), eq(x, y), eq(0, fractionalPart(2 * x))]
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
