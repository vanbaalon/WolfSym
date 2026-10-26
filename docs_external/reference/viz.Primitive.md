# viz.Primitive

> `viz.Primitive(_json: 'str')`  
> An immutable 2D scene primitive: the value of `point`, `line`, `circle`, `text`, `group`, ...

*Module:* `wolfsymb.viz`

## Details

- Primitives are immutable: `with_style(...)` and `transformed(T)` return new primitives. Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
p = viz.circle((0, 0), 1, stroke='#b94d31')
q = p.with_style(width=2).transformed(viz.translate(1, 0))
q.to_dict()['kind'], q.to_dict()['style'], q.to_dict()['transform'], p.to_dict()['style']
```
```text
= ('circle', {'stroke': '#b94d31', 'width': 2}, [1, 0, 0, 1, 1, 0], {'stroke': '#b94d31'})
```

## Related functions

[`viz.graphics`](viz.graphics.md) · [`viz.Style`](viz.Style-class.md) · [`viz.style`](viz.style.md) · [`viz.Transform`](viz.Transform.md) · [`viz.translate`](viz.translate.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
