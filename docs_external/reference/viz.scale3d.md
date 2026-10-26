# viz.scale3d

> `viz.scale3d(x, y=None, z=None)`  
> A `Transform3D` scaling by x (and y, z; default all equal).

*Module:* `wolfsymb.viz`

## Details

- Compose with `@` (`A @ B` applies B first); apply with `transform=` on 3D primitives and groups.

## Examples

### Basic examples

```python
viz.scale3d(2).matrix[:4]
```
```text
= (2.0, 0, 0, 0)
```

### Options

```python
viz.scale3d(2, y=3, z=4)
```
```text
= Transform3D(matrix=(2.0, 0, 0, 0, 0, 3.0, 0, 0, 0, 0, 4.0, 0, 0, 0, 0, 1))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `y` |  | `None` | scale factor along y (default: x, a uniform scale when z is also omitted) |
| `z` |  | `None` | scale factor along z (default: x, a uniform scale when y is also omitted) |

## Related functions

[`viz.rotate3d`](viz.rotate3d.md) · [`viz.camera3d`](viz.camera3d.md) · [`viz.translate3d`](viz.translate3d.md) · [`viz.light3d`](viz.light3d.md) · [`viz.Transform3D`](viz.Transform3D.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
