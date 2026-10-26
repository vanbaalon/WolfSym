# viz.translate3d

> `viz.translate3d(x, y, z)`  
> A `Transform3D` translating by (x, y, z).

*Module:* `wolfsymb.viz`

## Details

- Compose with `@` (`A @ B` applies B first); apply with `transform=` on 3D primitives and groups.

## Examples

### Basic examples

```python
viz.translate3d(1, 0, 0).matrix[:4]
```
```text
= (1, 0, 0, 1.0)
```

## Related functions

[`viz.Transform3D`](viz.Transform3D.md) · [`viz.rotate3d`](viz.rotate3d.md) · [`viz.Primitive3D`](viz.Primitive3D.md) · [`viz.scale3d`](viz.scale3d.md) · [`viz.graphics3d`](viz.graphics3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
