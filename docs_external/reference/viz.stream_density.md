# viz.stream_density

> `viz.stream_density(expressions, **options)`  
> Stream-density view of a planar field: the speed raster with trajectories on top.

*Module:* `wolfsymb.viz`

## Details

- Sampled on a grid in the browser like `viz.density`: the field options (`x=`, `y=` ranges, `resolution`, `colors`, `color_range`, `norm`, `levels`, `show_colorbar`, `mask`, `parameters`) and the figure options apply. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.

## Examples

### Basic examples

```python
fig = viz.stream_density([-y, x], x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'stream-density')]
```

## Related functions

[`viz.stream`](viz.stream.md) · [`viz.lic`](viz.lic.md) · [`viz.vector`](viz.vector.md) · [`viz.phase_portrait`](viz.phase_portrait.md) · [`viz.vector_data`](viz.vector_data.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
