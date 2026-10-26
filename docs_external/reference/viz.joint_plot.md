# viz.joint_plot

> `viz.joint_plot(points, **options)`  
> A scatter plot with the two marginal histograms, as a grid document.

*Module:* `wolfsymb.viz`

## Details

- A grid document: the scatter plot (extra keyword options go to `viz.list_plot`) and the histograms of the x and y values.

## Examples

### Basic examples

```python
fig = viz.joint_plot([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
len(fig.spec.to_dict()['panels'])
```
```text
= 3
```

## Related functions

[`viz.kde2d`](viz.kde2d.md) · [`viz.correlation`](viz.correlation.md) · [`viz.hexbin`](viz.hexbin.md) · [`viz.bar`](viz.bar.md) · [`viz.density_histogram`](viz.density_histogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
