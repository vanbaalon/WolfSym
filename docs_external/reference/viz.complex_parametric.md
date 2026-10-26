# viz.complex_parametric

> `viz.complex_parametric(expression, **options)`  
> The image of a real parameter interval under a complex expression, as a plane curve.

*Module:* `wolfsymb.viz`

## Details

- The image of the real parameter interval `t=(t, lo, hi)` under a complex expression, as a curve in the plane. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.

## Examples

### Basic examples

```python
fig = viz.complex_parametric(exp(I*t), t=(t, 0, 6))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'complex')]
```

## Related functions

[`viz.complex_list`](viz.complex_list.md) · [`viz.re_im`](viz.re_im.md) · [`viz.complex_heatmap`](viz.complex_heatmap.md) · [`viz.abs_arg`](viz.abs_arg.md) · [`viz.complex_grid`](viz.complex_grid.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
