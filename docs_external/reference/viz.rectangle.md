# viz.rectangle

> `viz.rectangle(lower, upper, **options)`  
> A rectangle from two opposite corners.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.rectangle((0, 0), (2, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['rectangle']
```

## Related functions

[`viz.polygon`](viz.polygon.md) · [`viz.circle`](viz.circle.md) · [`viz.arrow`](viz.arrow.md) · [`viz.ellipse`](viz.ellipse.md) · [`viz.line`](viz.line.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
