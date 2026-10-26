# viz.ternary

> `viz.ternary(points, *, labels=('A', 'B', 'C'), joined=False, **options)`  
> Points in a ternary diagram (nonnegative triples normalized to sum 1).

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.ternary([(1, 1, 1), (2, 1, 1)])
len(fig.spec.to_dict()['scene'])
```
```text
= 16
```

### Options

```python
fig = viz.ternary([(.2, .3, .5), (.4, .4, .2)], labels=('p', 'q', 'r'), joined=True)
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= line
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `"('A', 'B', 'C')"` | labels of the three vertices |
| `joined` |  | `False` | join the points by a line in input order (False: markers only) |

## Related functions

[`viz.calendar_heatmap`](viz.calendar_heatmap.md) · [`viz.radar`](viz.radar.md) · [`viz.ohlc`](viz.ohlc.md) · [`viz.parallel`](viz.parallel.md) · [`viz.timeline`](viz.timeline.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
