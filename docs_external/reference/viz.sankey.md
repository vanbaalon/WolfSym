# viz.sankey

> `viz.sankey(edges, *, labels=None, **options)`  
> Sankey diagram of a weighted acyclic flow; internal nodes must conserve the supplied flow.

*Module:* `wolfsymb.viz`

## Details

- Weighted acyclic flow. Internal nodes must conserve supplied flow.

## Examples

### Basic examples

```python
fig = viz.sankey([('a', 'b', 2), ('b', 'c', 2)])
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Options

```python
fig = viz.sankey([('a', 'b', 1)], labels={'a': 'A'})
len(fig.spec.to_dict()['scene'])
```
```text
= 5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | mapping node -> display label (default: the node itself) |

## Related functions

[`viz.dendrogram`](viz.dendrogram.md) · [`viz.chord`](viz.chord.md) · [`viz.tree`](viz.tree.md) · [`viz.project`](viz.project.md) · [`viz.graph`](viz.graph.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
