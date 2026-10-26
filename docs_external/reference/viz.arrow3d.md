# viz.arrow3d

> `viz.arrow3d(start, end, **options)`  
> A line shaft with a cone head.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.arrow3d((0, 0, 0), (1, 1, 1))]).spec.to_dict()['three']['nodes']]
```
```text
= ['arrow']
```

## Related functions

[`viz.line3d`](viz.line3d.md) · [`viz.sphere`](viz.sphere.md) · [`viz.point3d`](viz.point3d.md) · [`viz.cuboid`](viz.cuboid.md) · [`viz.clip_plane`](viz.clip_plane.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
