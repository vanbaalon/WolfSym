# viz.chord

> `viz.chord(matrix, *, labels=None, **options)`  
> Chord diagram of a symmetric nonnegative matrix.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.chord([[0, 1], [1, 0]])
len(fig.spec.to_dict()['scene'])
```
```text
= 5
```

### Options

```python
fig = viz.chord([[0, 1], [1, 0]], labels=['p', 'q'])
fig.spec.to_dict()['data_context']['labels']
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | group labels (default "1", "2", ...) |

## Related functions

[`viz.sankey`](viz.sankey.md) · [`viz.project`](viz.project.md) · [`viz.dendrogram`](viz.dendrogram.md) · [`viz.spatial`](viz.spatial.md) · [`viz.tree`](viz.tree.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
