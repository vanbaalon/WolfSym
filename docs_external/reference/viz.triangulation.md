# viz.triangulation

> `viz.triangulation(points, triangles=None, *, mode='tripcolor', levels=9, colors='viridis', color_range=None, show_colorbar=True, **options)`  
> Triangle-mesh view of (x, y, value) vertices; `mode=` is tripcolor, tricontour or tricontourf.

*Module:* `wolfsymb.viz`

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
| `triangles` |  | `None` |  |
| `mode` |  | `'tripcolor'` |  |
| `levels` |  | `9` |  |
| `colors` |  | `'viridis'` |  |
| `color_range` |  | `None` |  |
| `show_colorbar` |  | `True` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
