# viz.point3d

> `viz.point3d(position, **options)`  
> A point marker at a 3D position (size and color through the style options).

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.point3d((0, 0, 0))]).spec.to_dict()['three']['nodes']]
```
```text
= ['points']
```

## Related functions

[`viz.clip_plane`](viz.clip_plane.md) · [`viz.line3d`](viz.line3d.md) · [`viz.light3d`](viz.light3d.md) · [`viz.arrow3d`](viz.arrow3d.md) · [`viz.camera3d`](viz.camera3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
