# viz.Condition

> `viz.Condition(op: 'str', args: 'tuple')`  
> A native predicate node (`op`, `args`) built by `lt`, `le`, `gt`, `ge`, `eq`; combine with `&`, `|`, `~`.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
c = viz.lt(x, 1) & viz.gt(x, -1)
c.op, len(c.args)
```
```text
= ('and', 2)
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
