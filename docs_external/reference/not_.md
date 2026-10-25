# not_

> `not_(c)`  
> negation of a predicate.

*Module:* `wolfsymb`

## Details

- not_(not_(c)) = c; not_(true) = false. Mathematica `Not` (`!c`).
- Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN or (complex code) an ordered value is not real.
- Mathematica: `Not[c]`.

## Examples

### Basic examples

```python
not_(not_(lt(x, 1))), not_(true)
```
```text
= (x < 1, false)
```

### Scripts

```ws
not(1 < 0)
not(2 < 1 && 1 < 2)
```
```text
true
true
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
