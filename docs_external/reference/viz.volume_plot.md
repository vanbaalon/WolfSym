# viz.volume_plot

> `viz.volume_plot(f, x=(lo, hi), y=(lo, hi), z=(lo, hi))`  
> a ray-marched volume of f(x, y, z).

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments `x=(lo, hi)`, `y=(lo, hi)`, `z=(lo, hi)`.
- `mip` is a maximum-intensity projection, `iso` shows the first threshold crossing. Without WebGL, and in vector SVG/PDF, the volume appears as three orthogonal slices labeled as a preview.

## Examples

### Basic examples

```python
fig = viz.volume_plot(x*x + y*y + z*z, x=(-1, 1), y=(-1, 1), z=(-1, 1))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['volume']
```

```python
fig = viz.volume_plot(x*x + y*y + z*z, x=(-1, 1), y=(-1, 1), z=(-1, 1))
[n['mode'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['mip']
```

## Related functions

[`viz.slice_plot`](viz.slice_plot.md) · [`viz.list_volume_plot`](viz.list_volume_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
