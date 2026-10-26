# viz.list_plot

> `viz.list_plot(points, mode="scatter", ids=None, color=..., label=..., xrange=None, yrange=None)`  
> scatter plot of coordinate pairs.
>
> `viz.list_plot(points, mode="line" | "step" | "stem" | "area" | "lollipop")`  
> other drawing modes.

*Module:* `wolfsymb.viz`

## Details

- `points` are (x, y) pairs (missing values as `None`), or with `errors=` uncertainties. `ids` name the rows so that selections can link panels. `baseline` and `fill` apply to area and stem. Script: `listPlot`. `viz.list_line`, `step`, `stem`, `area`, `bubble`, `band`, `errorbar` are the same series with a fixed mode.
- Supplied data are kept as given: camera operations never rebin them.

## Examples

### Basic examples

```python
fig = viz.list_plot([(0, 1), (1, 3), (2, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode'], len(p['data'])) for p in d['plots']]
```
```text
= [('series', 'scatter', 3)]
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.list_plot(pts, mode='area', baseline=1, fill='#00ff00', color='#ff0000', label='L', marker_size=6)
p = fig.spec.to_dict()['plots'][0]
(p['mode'], p['baseline'], p['fill'], p['color'], p['label'], p['marker_size'])
```
```text
= ('area', 1, '#00ff00', '#ff0000', 'L', 6)
```

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.list_plot(pts, errors={'y': [(.1, .1), (.2, .2), (.1, .1), (.3, .3)]}, xrange=(-1, 5), yrange=(-1, 6))
d = fig.spec.to_dict()
(d['domain'], d['yrange'], list(d['plots'][0]['errors']))
```
```text
= ([-1, 5], [-1, 6], ['y'])
```

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.list_plot(pts, ids=['a', 'b', 'c', 'd'], metadata={'source': 'demo'})
fig.spec.to_dict()['plots'][0]['ids']
```
```text
= ['a', 'b', 'c', 'd']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `mode` |  | `'scatter'` | "scatter" (default), "line", "step", "stem", "lollipop", "area", "band" or "bubble" |
| `ids` |  | `None` | row identities, one per point (default "0", "1", ...), used by selection, probes and linked views |
| `color` |  | `'#3067c9'` | color of the markers and lines |
| `label` |  | `'\\text{Data}'` | legend label (LaTeX allowed) |
| `baseline` |  | `0` | y value from which stems, lollipops and areas are drawn |
| `marker_size` |  | `3` | marker size in pixels |
| `errors` |  | `None` | error bars {"x": ..., "y": ...}, each a number or one value or (minus, plus) pair per point (as `viz.errorbar`) |
| `fill` |  | `'#b8cdf0'` | fill color of areas and bands |
| `xrange` |  | `None` | (lo, hi) of the x axis (default: from the data) |
| `yrange` |  | `None` | (lo, hi) of the y axis (default: from the data) |
| `metadata` |  | `None` | a JSON object stored with the figure's data context |

## Related functions

[`listPlot`](listPlot.md) · [`viz.list_line`](viz.list_line.md) · [`viz.large_list_plot`](viz.large_list_plot.md) · [`viz.errorbar`](viz.errorbar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
