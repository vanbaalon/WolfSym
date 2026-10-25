# viz.kde2d

> `viz.kde2d(points, *, bandwidth=None, resolution=32, contours=False, **options)`  
> Two-dimensional Gaussian kernel density estimate (`contours=True` for contour lines).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.kde2d([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.kde2d(pts, bandwidth=0.3, resolution=16, contours=True)
fig.spec.to_dict()['data_context']['bandwidth']
```
```text
= [0.3, 0.3]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bandwidth` |  | `None` |  |
| `resolution` |  | `32` |  |
| `contours` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
