# lt

> `lt(a, b)`  
> a < b for real values.
>
> `le(a, b)`  
> a ≤ b.
>
> `gt(a, b)`  
> a > b, stored as lt(b, a).
>
> `ge(a, b)`  
> a ≥ b, stored as le(b, a).

*Module:* `wolfsymb`

## Details

- Typed predicates (not Python operators: `==` on expressions stays structural equality). L0: folded for numbers; lt(a, a) = false, le(a, a) = true. Ordering a non-real number raises `UnsupportedDomainError`.
- FacetIR text `a < b`, `a <= b`, `a > b`, `a >= b`; Mathematica `Less`, `LessEqual`, `Greater`, `GreaterEqual` (a < b < c is read as (a < b) && (b < c)).
- Evaluation: certified balls (`evaluate`, `truth`); a predicate used as a value is 1 or 0, an undecided one raises `NumericalPrecisionError` after raising the precision. `codegen.compile`: 1.0 / 0.0, NAN when an operand is NAN or (complex code) an ordered value is not real.
- Mathematica: `Less[a, b]`.

## Examples

### Basic examples

```python
lt(1, 2), gt(x, 0), ge(x, y)
```
```text
= (true, 0 < x, y <= x)
```

```python
truth(lt(x**2 + y**2, 1), {x: Fraction(1, 2), y: Fraction(1, 2)})
```
```text
= True
```

### Possible issues

```python
# raises: no ordering of non-real values
lt(1 + I, 2)
```
```text
! UnsupportedDomainError: 'lt' orders real values; a non-real number was given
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
