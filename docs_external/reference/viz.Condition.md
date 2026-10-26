# viz.Condition

> `viz.Condition(op: 'str', args: 'tuple')`  
> A native predicate node (`op`, `args`) built by `lt`, `le`, `gt`, `ge`, `eq`; combine with `&`, `|`, `~`.

*Module:* `wolfsymb.viz`

## Details

- Conditions are native predicates evaluated in the browser; combine them with `&`, `|` and `~`. They define `viz.region` plots and the `mask=` of field plots.

## Examples

### Basic examples

```python
c = viz.lt(x, 1) & viz.gt(x, -1)
c.op, len(c.args)
```
```text
= ('and', 2)
```

## Related functions

[`viz.eq`](viz.eq.md) · [`viz.ge`](viz.ge.md) · [`viz.gt`](viz.gt.md) · [`viz.le`](viz.le.md) · [`viz.lt`](viz.lt.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
