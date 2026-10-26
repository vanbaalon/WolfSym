# viz.lic

> `viz.lic(expressions, **options)`  
> Line integral convolution of a planar field (deterministic seeded noise, 24 steps).

*Module:* `wolfsymb.viz`

## Details

- Sampled on a grid in the browser like `viz.density`: the field options (`x=`, `y=` ranges, `resolution`, `colors`, `color_range`, `norm`, `levels`, `show_colorbar`, `mask`, `parameters`) and the figure options apply. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.

## Examples

### Basic examples

```python
fig = viz.lic([-y, x], x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'lic')]
```

## Related functions

[`viz.stream_density`](viz.stream_density.md) · [`viz.phase_portrait`](viz.phase_portrait.md) · [`viz.stream`](viz.stream.md) · [`viz.vector_data`](viz.vector_data.md) · [`viz.vector`](viz.vector.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
