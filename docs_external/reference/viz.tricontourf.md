# viz.tricontourf

> `viz.tricontourf(points, triangles=None, **options)`  
> Filled contours on a triangle mesh.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.tricontourf([(0, 0, 0), (1, 0, 1), (0, 1, 2), (1, 1, 3)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('triangles', 'tricontourf')]
```

### Options

```python
pts = [(0, 0, 1), (1, 0, 2), (0, 1, 3), (1, 1, 4)]
tri = [(0, 1, 3), (0, 3, 2)]
fig = viz.tricontourf(pts, triangles=tri)
fig.spec.to_dict()['plots'][0]['triangles']
```
```text
= [[0, 1, 3], [0, 3, 2]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `triangles` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
