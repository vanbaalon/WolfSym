# viz.complex_grid

> `viz.complex_grid(expression, **options)`  
> The image of the rectangular coordinate grid under a complex function.

*Module:* `wolfsymb.viz`

## Details

- Sampled on a grid in the browser like `viz.density`: the field options (`x=`, `y=` ranges, `resolution`, `colors`, `color_range`, `norm`, `levels`, `show_colorbar`, `mask`, `parameters`) and the figure options apply. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.

## Examples

### Basic examples

```python
fig = viz.complex_grid(z*z, x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'complex-grid')]
```

## Related functions

[`viz.complex_contour`](viz.complex_contour.md) · [`viz.complex_heatmap`](viz.complex_heatmap.md) · [`viz.complex_density`](viz.complex_density.md) · [`viz.complex_list`](viz.complex_list.md) · [`viz.complex_plot`](viz.complex_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
