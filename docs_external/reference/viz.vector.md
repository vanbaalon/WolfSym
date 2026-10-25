# viz.vector

> `viz.vector([u, v], x=(lo, hi), y=(lo, hi))`  
> arrows of the planar field (u, v).

*Module:* `wolfsymb.viz`

## Details

- Arrows can be normalized (`normalize=True`); the color maps the speed. For supplied grids use `viz.vector_data`.

## Examples

### Basic examples

```python
fig = viz.vector([-y, x], x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'vector')]
```

## Related functions

[`viz.stream`](viz.stream.md) · [`viz.phase_portrait`](viz.phase_portrait.md) · [`viz.vector_plot3d`](viz.vector_plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
