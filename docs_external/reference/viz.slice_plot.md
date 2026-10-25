# viz.slice_plot

> `viz.slice_plot(f, x=(lo, hi), y=(lo, hi), z=(lo, hi))`  
> f(x, y, z) on a plane through the box.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`.
- Plane position and orientation are edited in the viewer (View, Fields & sections).

## Examples

### Basic examples

```python
fig = viz.slice_plot(x + y + z, x=(-1, 1), y=(-1, 1), z=(-1, 1))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['slice']
```

## Related functions

[`viz.volume_plot`](viz.volume_plot.md) · [`viz.list_slice_plot`](viz.list_slice_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
