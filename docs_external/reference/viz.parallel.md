# viz.parallel

> `viz.parallel(rows, *, labels=None, ranges=None, **options)`  
> Parallel-coordinates plot of rows over axes with explicit ranges.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.parallel([[1, 2, 3], [2, 3, 1]])
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Options

```python
fig = viz.parallel([[1, 2, 3], [2, 3, 1]], labels=['p', 'q', 'r'], ranges=[(0, 5)] * 3)
d = fig.spec.to_dict()['data_context']
(d['labels'], d['ranges'])
```
```text
= (['p', 'q', 'r'], [[0, 5], [0, 5], [0, 5]])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | axis labels (default "1", "2", ...) |
| `ranges` |  | `None` | (lo, hi) per axis (default: the data range of each axis) |

## Related functions

[`viz.radar`](viz.radar.md) · [`viz.smith`](viz.smith.md) · [`viz.ternary`](viz.ternary.md) · [`viz.graph`](viz.graph.md) · [`viz.calendar_heatmap`](viz.calendar_heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
