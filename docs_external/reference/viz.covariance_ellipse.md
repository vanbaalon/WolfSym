# viz.covariance_ellipse

> `viz.covariance_ellipse(points, *, sigma=1, **options)`  
> The sample covariance ellipse of points at `sigma` standard deviations.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.covariance_ellipse([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.covariance_ellipse(pts, sigma=2)
fig.spec.to_dict()['data_context']['sigma']
```
```text
= 2
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `sigma` |  | `1` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
