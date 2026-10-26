# viz.Primitive3D

> `viz.Primitive3D(_json: 'str')`  
> An immutable 3D scene primitive: the value of `point3d`, `sphere`, `cuboid`, `group3d`, ...

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
s = viz.sphere((0, 0, 0), 2, color='#b94d31')
d = s.to_dict()
d['kind'], d['radius'], d['style']['color']
```
```text
= ('sphere', 2.0, '#b94d31')
```

## Related functions

[`viz.graphics3d`](viz.graphics3d.md) · [`viz.Transform3D`](viz.Transform3D.md) · [`viz.translate3d`](viz.translate3d.md) · [`viz.rotate3d`](viz.rotate3d.md) · [`viz.scale3d`](viz.scale3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
