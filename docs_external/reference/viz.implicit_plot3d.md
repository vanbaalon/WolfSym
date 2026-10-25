# viz.implicit_plot3d

> `viz.implicit_plot3d(f, level=0, x=(lo, hi), y=(lo, hi), z=(lo, hi))`  
> the surface f(x, y, z) = level.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`.
- The surface is sampled: no topology guarantee. Cut it with `viz.clip_plane`.

## Examples

### Basic examples

```python
fig = viz.implicit_plot3d(x*x + y*y + z*z - 1, x=(-2, 2), y=(-2, 2), z=(-2, 2))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['implicit']
```

## Related functions

[`viz.implicit`](viz.implicit.md) · [`viz.slice_plot`](viz.slice_plot.md) · [`viz.volume_plot`](viz.volume_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
