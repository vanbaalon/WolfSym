# viz.density_histogram

> `viz.density_histogram(points, **options)`  
> Two-dimensional histogram normalized to a density.

*Module:* `wolfsymb.viz`

## Details

- `viz.histogram2d(..., normalization="density")`. Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.density_histogram([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)], bins=2)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Related functions

[`viz.histogram2d`](viz.histogram2d.md) · [`viz.hexbin`](viz.hexbin.md) · [`viz.covariance_ellipse`](viz.covariance_ellipse.md) · [`viz.kde2d`](viz.kde2d.md) · [`viz.residual`](viz.residual.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
