# viz.hexbin

> `viz.hexbin(points, *, gridsize=20, weights=None, **options)`  
> Hexagonal binning of points.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.hexbin([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
len(fig.spec.to_dict()['scene'])
```
```text
= 5
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.hexbin(pts, gridsize=5, weights=[1, 2, 3, 4])
d = fig.spec.to_dict()['data_context']
(d['total_weight'], round(d['hex_radius'], 3))
```
```text
= (10.0, 0.395)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `gridsize` |  | `20` | number of hexagons across the x range (2 to 64) |
| `weights` |  | `None` | nonnegative weights of the observations, one per value (default: 1 each; the total must be positive) |

## Related functions

[`viz.density_histogram`](viz.density_histogram.md) · [`viz.kde2d`](viz.kde2d.md) · [`viz.histogram2d`](viz.histogram2d.md) · [`viz.joint_plot`](viz.joint_plot.md) · [`viz.covariance_ellipse`](viz.covariance_ellipse.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
