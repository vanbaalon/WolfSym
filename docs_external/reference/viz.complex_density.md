# viz.complex_density

> `viz.complex_density(expression, *, component='abs', **options)`  
> A real component (`re`, `im`, `abs`, `logabs`, `arg`) of a complex function as a density plot.

*Module:* `wolfsymb.viz`

## Details

- Sampled on a grid in the browser like `viz.density`: the field options (`x=`, `y=` ranges, `resolution`, `colors`, `color_range`, `norm`, `levels`, `show_colorbar`, `mask`, `parameters`) and the figure options apply. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.

## Examples

### Basic examples

```python
fig = viz.complex_density(z*z, x=(-2, 2), y=(-2, 2), component='re')
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `component` |  | `'abs'` | scalar shown: "abs" (default), "re", "im", "arg" or "logabs" |

## Related functions

[`viz.complex_plot`](viz.complex_plot.md) · [`viz.complex_contour`](viz.complex_contour.md) · [`viz.complex_grid`](viz.complex_grid.md) · [`viz.complex_heatmap`](viz.complex_heatmap.md) · [`viz.complex_list`](viz.complex_list.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
