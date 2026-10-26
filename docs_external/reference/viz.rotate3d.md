# viz.rotate3d

> `viz.rotate3d(angle, axis=(0, 0, 1))`  
> A `Transform3D` rotating by an angle (radians) about an axis (default z).

*Module:* `wolfsymb.viz`

## Details

- Compose with `@` (`A @ B` applies B first); apply with `transform=` on 3D primitives and groups.

## Examples

### Basic examples

```python
viz.rotate3d(0).matrix[:4]
```
```text
= (1.0, 0.0, 0.0, 0)
```

### Options

```python
viz.rotate3d(1.0, axis=(1, 0, 0))
```
```text
= Transform3D(matrix=(1.0, 0.0, 0.0, 0, 0.0, 0.5403023058681398, -0.8414709848078965, 0, 0.0, 0.8414709848078965, 0.5403023058681398, 0, 0, 0, 0, 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `axis` |  | `'(0, 0, 1)'` | rotation axis (nonzero; it is normalized) |

## Related functions

[`viz.translate3d`](viz.translate3d.md) · [`viz.scale3d`](viz.scale3d.md) · [`viz.Transform3D`](viz.Transform3D.md) · [`viz.camera3d`](viz.camera3d.md) · [`viz.Primitive3D`](viz.Primitive3D.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
