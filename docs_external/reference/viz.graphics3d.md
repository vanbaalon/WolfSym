# viz.graphics3d

> `viz.graphics3d(primitives, camera=None, lights=...)`  
> a 3D scene from primitives.

*Module:* `wolfsymb.viz`

## Details

- 3D primitives: `point3d`, `line3d`, `arrow3d`, `sphere`, `cuboid`, `cylinder`, `cone`, `polygon3d`, `text3d`, `mesh`, `group3d`; `camera3d`, `light3d`, `clip_plane` configure the view. Transforms `translate3d`, `rotate3d`, `scale3d` compose with `@` (rightmost first).

## Examples

### Basic examples

```python
scene = viz.graphics3d([viz.sphere((0, 0, 0), 1), viz.cuboid()])
[n['kind'] for n in scene.spec.to_dict()['three']['nodes']]
```
```text
= ['sphere', 'box']
```

## Related functions

[`viz.graphics`](viz.graphics.md) · [`viz.surface`](viz.surface.md) · [`viz.camera3d`](viz.camera3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
