# viz.radar

> `viz.radar(rows, *, labels=None, ranges=None, **options)`  
> Radar chart of rows over axes with explicit ranges.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.radar([[1, 2, 3], [2, 3, 1]])
len(fig.spec.to_dict()['scene'])
```
```text
= 12
```

### Options

```python
fig = viz.radar([[1, 2, 3], [2, 3, 1]], labels=['p', 'q', 'r'], ranges=[(0, 5)] * 3)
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
| `ranges` |  | `None` | (lo, hi) per axis (default: (0, max(1, largest value))) |

## Related functions

[`viz.ternary`](viz.ternary.md) · [`viz.parallel`](viz.parallel.md) · [`viz.calendar_heatmap`](viz.calendar_heatmap.md) · [`viz.smith`](viz.smith.md) · [`viz.ohlc`](viz.ohlc.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
