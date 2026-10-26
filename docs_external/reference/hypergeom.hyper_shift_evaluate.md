# hypergeom.hyper_shift_evaluate

> `hypergeom.hyper_shift_evaluate(F, direction, N)`  
> F(params + N·direction) by the stable recurrence, with anchors from mpmath.

*Module:* `wolfsymb.hypergeom`

## Details

- Anchors F and F(params + direction) are computed by mpmath (a non-certified comparator); the planner (HG-07) supplies certified anchors.

## Examples

### Basic examples

```python
r = hyper_shift_evaluate(F, (1, 0, 0), 60, values={a: Fraction(1, 3), b: Fraction(1, 2), c: Fraction(3, 4)}, z=Fraction(1, 2), digits=30, solution='auto')
r.method
```
```text
= forward
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `values` |  | `None` | values {symbol: number} of the parameters (and z), substituted first |
| `z` |  | `None` | the numerical argument |
| `digits` | int | `30` | correct digits required of the result |
| `solution` |  | `'auto'` | 'auto', 'minimal' or 'dominant', passed to propagate_recurrence |

## Related functions

[`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
