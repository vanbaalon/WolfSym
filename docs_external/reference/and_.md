# and_

> `and_(c1, c2, ...)`  
> the conjunction c1 ∧ c2 ∧ … of conditions (three-valued).
>
> `or_(c1, c2, ...)`  
> the disjunction c1 ∨ c2 ∨ … of conditions (three-valued).

*Module:* `wolfsymb`

## Details

- Flattened, sorted, duplicates and identity elements removed, decided by an absorbing element; and_() = true, or_() = false. Evaluation is Kleene's three-valued logic: one false part decides and_, otherwise an undecided part leaves it undecided.
- FacetIR `a && b`, `a || b`; Mathematica `And`, `Or`.
- Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN or (complex code) an ordered value is not real.
- Mathematica: `And[a, b]`.

## Examples

### Basic examples

```python
and_(lt(x, 1), true, gt(x, 0), lt(x, 1))
```
```text
= 0 < x && x < 1
```

```python
or_(lt(x, 1), true), and_()
```
```text
= (true, true)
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
