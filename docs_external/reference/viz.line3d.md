# viz.line3d

> `viz.line3d(points, **options)`  
> A 3D polyline through a list of points, drawn with a screen-width stroke.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.line3d([(0, 0, 0), (1, 1, 1)])]).spec.to_dict()['three']['nodes']]
```
```text
= ['line']
```

## Related functions

[`viz.point3d`](viz.point3d.md) · [`viz.arrow3d`](viz.arrow3d.md) · [`viz.clip_plane`](viz.clip_plane.md) · [`viz.sphere`](viz.sphere.md) · [`viz.light3d`](viz.light3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
