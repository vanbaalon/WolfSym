# viz.list_volume_plot

> `viz.list_volume_plot(data, **options)`  
> Volume rendering of a supplied uniform grid in [z][y][x] order (`None` marks missing samples).

*Module:* `wolfsymb.viz`

## Details

- Uniform scalar grid in [z][y][x] order; None marks missing samples.

## Examples

### Basic examples

```python
fig = viz.list_volume_plot([[[0, 1], [1, 2]], [[1, 2], [2, 3]]])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['volume']
```

## Related functions

[`viz.list_plot3d`](viz.list_plot3d.md) · [`viz.list_isosurface`](viz.list_isosurface.md) · [`viz.mesh`](viz.mesh.md) · [`viz.list_slice_plot`](viz.list_slice_plot.md) · [`viz.stream_plot3d`](viz.stream_plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
