# viz.le

> `viz.le(a, b)`  
> The native predicate a <= b.

*Module:* `wolfsymb.viz`

## Details

- Conditions are native predicates evaluated in the browser; combine them with `&`, `|` and `~`. They define `viz.region` plots and the `mask=` of field plots.

## Examples

### Basic examples

```python
viz.le(x, 1).op
```
```text
= le
```

## Related functions

[`viz.lt`](viz.lt.md) · [`viz.gt`](viz.gt.md) · [`viz.region`](viz.region.md) · [`viz.ge`](viz.ge.md) · [`viz.implicit`](viz.implicit.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
