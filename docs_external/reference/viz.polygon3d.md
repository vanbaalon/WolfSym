# viz.polygon3d

> `viz.polygon3d(points, **options)`  
> A planar polygon (boundary triangulation; use `mesh` for explicit triangles).

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.polygon3d([(0, 0, 0), (1, 0, 0), (0, 1, 0)])]).spec.to_dict()['three']['nodes']]
```
```text
= ['polygon']
```

## Related functions

[`viz.cone`](viz.cone.md) · [`viz.text3d`](viz.text3d.md) · [`viz.cylinder`](viz.cylinder.md) · [`viz.group3d`](viz.group3d.md) · [`viz.cuboid`](viz.cuboid.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
