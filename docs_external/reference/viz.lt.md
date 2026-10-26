# viz.lt

> `viz.lt(a, b)`  
> The native predicate a < b, for `region`, masks and piecewise.

*Module:* `wolfsymb.viz`

## Details

- Conditions are native predicates evaluated in the browser; combine them with `&`, `|` and `~`. They define `viz.region` plots and the `mask=` of field plots.

## Examples

### Basic examples

```python
viz.lt(x, 1).op
```
```text
= lt
```

## Related functions

[`viz.region`](viz.region.md) · [`viz.le`](viz.le.md) · [`viz.implicit`](viz.implicit.md) · [`viz.gt`](viz.gt.md) · [`viz.contourf`](viz.contourf.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
