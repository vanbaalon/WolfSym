# viz.histogram2d

> `viz.histogram2d(points, *, bins=16, weights=None, normalization='count', xrange=None, yrange=None, **options)`  
> Two-dimensional histogram of points; counts are checked to be conserved.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.histogram2d([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)], bins=2)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.histogram2d(pts, bins=2, normalization='probability', weights=[1, 2, 3, 4], xrange=(-1, 4), yrange=(-1, 5))
fig.spec.to_dict()['data_context'].get('normalization')
```
```text
= probability
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bins` |  | `16` | bins per axis: an integer, or a pair (x bins, y bins), each an integer or a list of edges |
| `weights` |  | `None` | nonnegative weights of the observations, one per value (default: 1 each; the total must be positive) |
| `normalization` |  | `'count'` | "count" (default), "probability" or "density" |
| `xrange` |  | `None` | (lo, hi) of the x bins (default: the data range) |
| `yrange` |  | `None` | (lo, hi) of the y bins (default: the data range) |

## Related functions

[`viz.covariance_ellipse`](viz.covariance_ellipse.md) · [`viz.density_histogram`](viz.density_histogram.md) · [`viz.residual`](viz.residual.md) · [`viz.hexbin`](viz.hexbin.md) · [`viz.pp`](viz.pp.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
