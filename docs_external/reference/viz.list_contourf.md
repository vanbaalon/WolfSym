# viz.list_contourf

> `viz.list_contourf(values, **options)`  
> Filled contours of a supplied scalar grid.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.list_contourf([[0, 1, 2], [1, 2, 3], [2, 3, 4]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'contourf')]
```

## Related functions

[`viz.list_contour`](viz.list_contour.md) · [`viz.triangulation`](viz.triangulation.md) · [`viz.categorical_heatmap`](viz.categorical_heatmap.md) · [`viz.tripcolor`](viz.tripcolor.md) · [`viz.sparsity`](viz.sparsity.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
