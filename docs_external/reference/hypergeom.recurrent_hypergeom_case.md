# hypergeom.recurrent_hypergeom_case

> `hypergeom.recurrent_hypergeom_case(name='minimal_solution')`  
> a RecurrenceCase: a target head, anchor shift, recurrence direction and length (the HGE §12.5 fixtures 'minimal_solution' and 'dominant_solution').

*Module:* `wolfsymb.hypergeom`

## Details

- 'minimal_solution': y(n) = 2F1(1/3, 1/2; 3/4 + n; 1/10), n = 120, anchors at n = 0, 1; the characteristic roots are 1 and (z − 1)/z = −9, so the wanted solution is minimal and naive forward recurrence loses about 114 digits. 'dominant_solution': y(n) = 2F1(1/3 + n, 1/2; 3/4; 1/2), n = 60 (forward recurrence is stable).
- hyper_plan and hyper_eval accept a RecurrenceCase as F or as anchor=.

## Examples

### Basic examples

```python
rc = recurrent_hypergeom_case('minimal_solution')
rc.target, rc.anchor_shift, rc.N
```
```text
= (hypergeometric2F1(1/3, 1/2, 483/4, 1/10), (0, 0, -120), 120)
```

```python
p = hyper_plan(rc, method='parameter_shifts', digits=40)
p.direction
```
```text
= olver
```

### Options

```python
recurrent_hypergeom_case(name='dominant_solution').target
```
```text
= hypergeometric2F1(181/3, 1/2, 3/4, 1/2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` | str | `'minimal_solution'` | 'minimal_solution' (default) or 'dominant_solution' |

## Related functions

[`hypergeom.hyper_plan`](hypergeom.hyper_plan.md) · [`hypergeom.propagate_recurrence`](hypergeom.propagate_recurrence.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
