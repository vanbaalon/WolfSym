# viz.stream_plot3d

> `viz.stream_plot3d([u, v, w], x=(lo, hi), y=(lo, hi), z=(lo, hi))`  
> streamlines of a 3D field.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`.

## Examples

### Basic examples

```python
fig = viz.stream_plot3d([-y, x, 1 + 0*z], x=(-1, 1), y=(-1, 1), z=(-1, 1))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['stream']
```

## Related functions

[`viz.vector_plot3d`](viz.vector_plot3d.md) · [`viz.stream`](viz.stream.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
