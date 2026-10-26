# viz.tree

> `viz.tree(edges, root=None, labels=None)`  
> a rooted tree layout.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.graph` with a layered layout (leaves spaced evenly, parents centred over their children). Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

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
| `root` |  | `None` | the root node (default: the unique node without a parent) |
| `labels` |  | `None` | mapping node -> display label (default: the node itself) |

## Related functions

[`viz.graph`](viz.graph.md) · [`viz.dendrogram`](viz.dendrogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
