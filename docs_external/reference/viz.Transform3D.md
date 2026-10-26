# viz.Transform3D

> `viz.Transform3D(matrix: 'tuple')`  
> A row-major 4 x 4 affine matrix for 3D groups; `A @ B` applies B first.

*Module:* `wolfsymb.viz`

## Details

- Compose with `@` (`A @ B` applies B first); apply with `transform=` on 3D primitives and groups.

## Examples

### Basic examples

```python
(viz.translate3d(1, 0, 0) @ viz.scale3d(2)).matrix[:4]
```
```text
= (2.0, 0.0, 0.0, 1.0)
```

## Related functions

[`viz.Primitive3D`](viz.Primitive3D.md) · [`viz.translate3d`](viz.translate3d.md) · [`viz.graphics3d`](viz.graphics3d.md) · [`viz.rotate3d`](viz.rotate3d.md) · [`viz.scale3d`](viz.scale3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
