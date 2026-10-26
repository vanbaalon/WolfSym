# viz.triangulation

> `viz.triangulation(points, triangles=None, *, mode='tripcolor', levels=9, colors='viridis', color_range=None, show_colorbar=True, **options)`  
> Triangle-mesh view of (x, y, value) vertices; `mode=` is tripcolor, tricontour or tricontourf.

*Module:* `wolfsymb.viz`

## Details

- Points are (x, y, value). `triangles` (index triples) default to a Delaunay triangulation of the (x, y) points; the options of `viz.triangulation` (`levels`, `colors`, `color_range`, `show_colorbar`) apply.

## Examples

### Basic examples

```python
fig = viz.triangulation([(0, 0, 0), (1, 0, 1), (0, 1, 2), (1, 1, 3)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('triangles', 'tripcolor')]
```

### Options

```python
pts = [(0, 0, 1), (1, 0, 2), (0, 1, 3), (1, 1, 4)]
tri = [(0, 1, 3), (0, 3, 2)]
fig = viz.triangulation(pts, triangles=tri, mode='tricontourf', levels=3, colors='heat', color_range=(0, 9), show_colorbar=False)
p = fig.spec.to_dict()['plots'][0]
(p['mode'], p['triangles'], p['levels'], p['color_scale']['domain'], p['show_colorbar'])
```
```text
= ('tricontourf', [[0, 1, 3], [0, 3, 2]], [2.25, 4.5, 6.75], [0, 9], False)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `triangles` |  | `None` | triangles as triples of point indices (default: a Delaunay triangulation of the points) |
| `mode` |  | `'tripcolor'` | "tripcolor" (default), "tricontour" or "tricontourf" |
| `levels` |  | `9` | number of contour levels or an explicit list of levels |
| `colors` |  | `'viridis'` | a palette name ("viridis", "diverging", "gray", "heat", "phase") or a list of colors |
| `color_range` |  | `None` | (lo, hi) of the color scale (default: the range of the values) |
| `show_colorbar` |  | `True` | draw the colorbar |

## Related functions

[`viz.list_contourf`](viz.list_contourf.md) · [`viz.tripcolor`](viz.tripcolor.md) · [`viz.list_contour`](viz.list_contour.md) · [`viz.tricontour`](viz.tricontour.md) · [`viz.categorical_heatmap`](viz.categorical_heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
