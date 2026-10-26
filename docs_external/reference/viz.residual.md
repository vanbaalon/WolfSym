# viz.residual

> `viz.residual(observed, predicted, **options)`  
> Residual plot: observed minus predicted against predicted.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.residual([1, 2, 3], [1.1, 1.9, 3.2])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

## Related functions

[`viz.pp`](viz.pp.md) · [`viz.covariance_ellipse`](viz.covariance_ellipse.md) · [`viz.qq`](viz.qq.md) · [`viz.histogram2d`](viz.histogram2d.md) · [`viz.quantile`](viz.quantile.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
