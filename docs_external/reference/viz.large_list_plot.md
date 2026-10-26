# viz.large_list_plot

> `viz.large_list_plot(points, mode="scatter")`  
> up to 200 000 finite pairs, packed.

*Module:* `wolfsymb.viz`

## Details

- Buffers are float64, little-endian, base64 with shape and SHA-256, validated in Python and the browser. The overview keeps the first, last, minimum and maximum rows per pixel bin; zooming refines to the original rows when at most 2000 remain. Line x values must be nondecreasing. `viz.unpack_data` recovers the original rows.

## Examples

### Basic examples

```python
fig = viz.large_list_plot([(i, i*i) for i in range(50)], mode='line')
len(viz.unpack_data(fig))
```
```text
= 50
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.large_list_plot(pts, color='#ff0000', label='L', xrange=(-1, 5), yrange=(-1, 6))
d = fig.spec.to_dict()
(d['domain'], d['yrange'], d['plots'][0]['color'])
```
```text
= ([-1, 5], [-1, 6], '#ff0000')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `mode` |  | `'scatter'` | "scatter" (default) or "line" (x must be nondecreasing) |
| `label` |  | `'\\text{Data}'` | legend label (LaTeX allowed) |
| `color` |  | `'#3067c9'` | color of the markers or the line |
| `xrange` |  | `None` | (lo, hi) of the x axis (default: from the data) |
| `yrange` |  | `None` | (lo, hi) of the y axis (default: from the data) |

## Related functions

[`viz.large_heatmap`](viz.large_heatmap.md) · [`viz.unpack_data`](viz.unpack_data.md) · [`viz.list_plot`](viz.list_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
