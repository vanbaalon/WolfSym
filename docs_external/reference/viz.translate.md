# viz.translate

> `viz.translate(x, y)`  
> A `Transform` translating by (x, y).

*Module:* `wolfsymb.viz`

## Details

- Compose transforms with `@` (`A @ B` applies B first); apply one with `transform=` or `Primitive.transformed(T)`.

## Examples

### Basic examples

```python
viz.translate(1, 2).matrix
```
```text
= (1, 0, 0, 1, 1, 2)
```

## Related functions

[`viz.Transform`](viz.Transform.md) · [`viz.rotate`](viz.rotate.md) · [`viz.style`](viz.style.md) · [`viz.scale`](viz.scale.md) · [`viz.Style`](viz.Style-class.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
