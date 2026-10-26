# viz.sparsity

> `viz.sparsity(values, **options)`  
> Nonzero pattern of a matrix.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.sparsity([[1, 0], [0, 1]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Related functions

[`viz.matrix_plot`](viz.matrix_plot.md) · [`viz.categorical_heatmap`](viz.categorical_heatmap.md) · [`viz.heatmap`](viz.heatmap.md) · [`viz.list_contour`](viz.list_contour.md) · [`viz.list_contourf`](viz.list_contourf.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
