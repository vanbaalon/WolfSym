# viz.group3d

> `viz.group3d(*children, **options)`  
> A group of 3D primitives with a hierarchical affine transform and metadata.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.group3d(viz.sphere(), transform=viz.translate3d(1, 0, 0))]).spec.to_dict()['three']['nodes']]
```
```text
= ['group']
```

## Related functions

[`viz.text3d`](viz.text3d.md) · [`viz.polygon3d`](viz.polygon3d.md) · [`viz.cone`](viz.cone.md) · [`viz.cylinder`](viz.cylinder.md) · [`viz.cuboid`](viz.cuboid.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
