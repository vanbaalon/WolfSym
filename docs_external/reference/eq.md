# eq

> `eq(a, b)`  
> the predicate a = b.
>
> `ne(a, b)`  
> a ≠ b.

*Module:* `wolfsymb`

## Details

- Symmetric: the arguments are stored in canonical order. L0: folded for numbers and identical arguments.
- `truth` decides equality of closed values by certified balls when they separate, otherwise by the exact zero test (radicals reduced modulo their relations); still undecided gives `Unknown`, never false.
- Mathematica `Equal`, `Unequal`; FacetIR `eq(a, b)`, `a != b`.
- Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN or (complex code) an ordered value is not real.
- Mathematica: `Equal[a, b]`.

## Examples

### Basic examples

```python
eq(y, x), ne(3, 3)
```
```text
= (eq(x, y), false)
```

```python
truth(eq((sqrt(2) + 1)**2, 3 + 2*sqrt(2)))
```
```text
= True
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
