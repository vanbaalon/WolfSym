# viz.vector_plot3d

> `viz.vector_plot3d([u, v, w], x=(lo, hi), y=(lo, hi), z=(lo, hi))`  
> arrows of a 3D field on a lattice.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`.

## Examples

### Basic examples

```python
fig = viz.vector_plot3d([-y, x, 1 + 0*z], x=(-1, 1), y=(-1, 1), z=(-1, 1))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['vector']
```

## Related functions

[`viz.stream_plot3d`](viz.stream_plot3d.md) · [`viz.vector`](viz.vector.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
