# viz.tree

> `viz.tree(edges, root=None, labels=None)`  
> a rooted tree layout.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.tree([('r', 'a'), ('r', 'b')], root='r')
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Options

```python
fig = viz.tree([('a', 'b'), ('a', 'c')], labels={'a': 'A'})
fig.spec.to_dict()['data_context']['nodes']
```
```text
= {'a': 'A', 'b': 'b', 'c': 'c'}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `root` |  | `None` |  |
| `labels` |  | `None` |  |

## Related functions

[`viz.graph`](viz.graph.md) · [`viz.dendrogram`](viz.dendrogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
