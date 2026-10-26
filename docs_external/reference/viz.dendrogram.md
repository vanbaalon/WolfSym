# viz.dendrogram

> `viz.dendrogram(linkage, *, labels=None, **options)`  
> Dendrogram of ascending linkage rows (a, b, distance, size).

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.dendrogram([(0, 1, 1.0, 2), (2, 3, 2.0, 3)])
len(fig.spec.to_dict()['scene'])
```
```text
= 2
```

### Options

```python
fig = viz.dendrogram([[0, 1, 1.0, 2]], labels=['p', 'q'])
fig.spec.to_dict()['data_context']['labels']
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | leaf labels (default "0", "1", ...) |

## Related functions

[`viz.tree`](viz.tree.md) · [`viz.sankey`](viz.sankey.md) · [`viz.graph`](viz.graph.md) · [`viz.chord`](viz.chord.md) · [`viz.smith`](viz.smith.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
