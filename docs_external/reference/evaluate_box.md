# evaluate_box

> `evaluate_box(outputs, inputs, boxes, prec=64, time_limit=None)`  
> outward enclosures of the outputs over whole boxes of inputs: a `BoxResult`.

*Module:* `wolfsymb`

## Details

- Set-valued evaluation, kept apart from point evaluation (`evaluate_batch`): each box gives every input an interval, as a number, `(lo, hi)`, or complex corners `(lo, hi)` of a rectangle (floats are exact binary values). The natural interval extension in ball arithmetic at `prec` bits: piecewise gives the hull of the branches that may be chosen, floor/round/sign/unitStep the hull of their values, and a principal value across a cut is enclosed from both sides.
- Statuses (`BOX_STATUS`): `certified` (every value over the box lies in the bounds); `unknown` (no finite enclosure: a pole, singular or undefined point, or a real-only function off the real axis, may lie in the box; not a proof that one does); `unresolved` (time limit or `interrupt_all()`); `unsupported`; `domainInvalid`.
- `BoxResult`: arrays `lower`, `upper` (real parts) and `imag_lower`, `imag_upper` of outward-rounded doubles, `status`; `bounds(i, j)`, `message(i, j)`, `counts()`; `dependency` per output: an input occurs more than once, so the bounds may be wider than the true range. Midpoint-radius arithmetic overestimates further for wide boxes; the bounds tighten as boxes are subdivided.
- A certified bound away from 0 proves that a contour cell has no zero; equal corner signs prove nothing about its inside. No topology is claimed.

## Examples

### Basic examples

```python
res = evaluate_box([x**2 - 2*x, 1/(x - 1)], [x], [[(0, Fraction(1, 2))], [(0, 2)]])
res
```
```text
= BoxResult(2 boxes x 2 outputs, {'certified': 3, 'unknown': 1})
```

```python
res.bounds(0, 0), res.status_name(1, 1)
```
```text
= ((-1.1250000037252903, 0.2500000037252903), 'unknown')
```

```python
res.dependency
```
```text
= [True, False]
```

### Scope

```python
evaluate_box([log(x)], [x], [[(-2 - 1j, -1 + 1j)]]).bounds(0, 0)
```
```text
= ((-2.7939677238464355e-09, 0.8047189600765705), (-3.1415926553308964, 3.1415926553308964))
```

```python
evaluate_box([piecewise([(-1, lt(x, 0))], default=x), floor(x)], [x], [[(-1, 1)]]).bounds(0, 1)
```
```text
= (-1.0, 1.0)
```

### Options

```python
res = evaluate_box([x**2], [x], [[(1, 2)], [(3, 4)]], prec=96, time_limit=10)
res.bounds(1, 0)
```
```text
= (8.499999985098839, 16.00000001490116)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `prec` | int | `64` | Outward enclosures of ``outputs`` over each box (a row giving every input an interval: a number, (lo, hi), or complex corners (lo, hi) of a rectangle), by the natural interval extension in ball arithmetic at ``prec`` bits. |
| `time_limit` | float \| None | `None` | See BoxResult for the statuses; ``time_limit`` leaves the remaining boxes ``unresolved``. |

## Related functions

[`evaluate_batch`](evaluate_batch.md) · [`evaluate`](evaluate.md) · [`domain_info`](domain_info.md)

## Guides

[Calculus, series, limits and numerics](guide-calculus.md)
