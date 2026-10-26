# viz.list_isosurface

> `viz.list_isosurface(data, **options)`  
> Isosurface of a supplied uniform scalar grid at `level`.

*Module:* `wolfsymb.viz`

## Details

- A supplied uniform scalar grid in [z][y][x] order (`None` marks missing samples); options as for `viz.list_volume_plot`.

## Examples

### Basic examples

```python
fig = viz.list_isosurface([[[0, 1], [1, 2]], [[1, 2], [2, 3]]], level=1)
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['implicit']
```

## Related functions

[`viz.list_volume_plot`](viz.list_volume_plot.md) · [`viz.list_slice_plot`](viz.list_slice_plot.md) · [`viz.list_plot3d`](viz.list_plot3d.md) · [`viz.mesh`](viz.mesh.md) · [`viz.stream_plot3d`](viz.stream_plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
