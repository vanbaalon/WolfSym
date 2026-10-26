# viz.list_slice_plot

> `viz.list_slice_plot(data, **options)`  
> Slice plane through a supplied uniform scalar grid.

*Module:* `wolfsymb.viz`

## Details

- A supplied uniform scalar grid in [z][y][x] order (`None` marks missing samples); options as for `viz.list_volume_plot` (resolution 32 by default).

## Examples

### Basic examples

```python
fig = viz.list_slice_plot([[[0, 1], [1, 2]], [[1, 2], [2, 3]]])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['slice']
```

## Related functions

[`viz.list_isosurface`](viz.list_isosurface.md) · [`viz.list_volume_plot`](viz.list_volume_plot.md) · [`viz.list_plot3d`](viz.list_plot3d.md) · [`viz.mesh`](viz.mesh.md) · [`viz.stream_plot3d`](viz.stream_plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
