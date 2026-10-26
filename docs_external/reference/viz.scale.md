# viz.scale

> `viz.scale(x, y=None)`  
> A `Transform` scaling by x (and y; default y = x).

*Module:* `wolfsymb.viz`

## Details

- Compose transforms with `@` (`A @ B` applies B first); apply one with `transform=` or `Primitive.transformed(T)`.

## Examples

### Basic examples

```python
viz.scale(2).matrix
```
```text
= (2, 0, 0, 2, 0, 0)
```

## Related functions

[`viz.rotate`](viz.rotate.md) · [`viz.point`](viz.point.md) · [`viz.translate`](viz.translate.md) · [`viz.line`](viz.line.md) · [`viz.Transform`](viz.Transform.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
