# viz.style

> `viz.style(**kwargs)`  
> A `Style` value: stroke, fill, width, opacity, dash, linecap, linejoin, size, font_size.

*Module:* `wolfsymb.viz`

## Details

- Unspecified properties inherit from the containing group. Colors are hexadecimal or named; widths and sizes are in screen pixels.

## Examples

### Basic examples

```python
viz.style(stroke='#b94d31', width=2, dash=(4, 2)).stroke
```
```text
= #b94d31
```

## Related functions

[`viz.Style`](viz.Style-class.md) · [`viz.Transform`](viz.Transform.md) · [`viz.Primitive`](viz.Primitive.md) · [`viz.translate`](viz.translate.md) · [`viz.graphics`](viz.graphics.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
