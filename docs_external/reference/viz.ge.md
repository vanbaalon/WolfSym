# viz.ge

> `viz.ge(a, b)`  
> The native predicate a >= b.

*Module:* `wolfsymb.viz`

## Details

- Conditions are native predicates evaluated in the browser; combine them with `&`, `|` and `~`. They define `viz.region` plots and the `mask=` of field plots.

## Examples

### Basic examples

```python
viz.ge(x, 1).op
```
```text
= ge
```

## Related functions

[`viz.gt`](viz.gt.md) · [`viz.eq`](viz.eq.md) · [`viz.le`](viz.le.md) · [`viz.Condition`](viz.Condition.md) · [`viz.lt`](viz.lt.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
