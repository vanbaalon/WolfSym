# viz.tripcolor

> `viz.tripcolor(points, triangles=None, **options)`  
> Colors triangles of (x, y, value) vertices (supplied triangles or Delaunay, at most 500 points).

*Module:* `wolfsymb.viz`

## Details

- `viz.triangulation` with a fixed `mode`; `triangles` (index triples) default to a Delaunay triangulation of the (x, y) points; the options of `viz.triangulation` (`levels`, `colors`, `color_range`, `show_colorbar`) apply.

## Examples

### Basic examples

```python
fig = viz.tripcolor([(0, 0, 0), (1, 0, 1), (0, 1, 2), (1, 1, 3)])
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
fig = viz.tripcolor(pts, triangles=tri)
fig.spec.to_dict()['plots'][0]['triangles']
```
```text
= [[0, 1, 3], [0, 3, 2]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `triangles` |  | `None` | triangles as triples of point indices (default: a Delaunay triangulation of the points) |

## Related functions

[`viz.triangulation`](viz.triangulation.md) · [`viz.tricontour`](viz.tricontour.md) · [`viz.list_contourf`](viz.list_contourf.md) · [`viz.tricontourf`](viz.tricontourf.md) · [`viz.list_contour`](viz.list_contour.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
