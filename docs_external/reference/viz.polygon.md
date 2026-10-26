# viz.polygon

> `viz.polygon(points, **options)`  
> A closed polygon, optionally filled.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.polygon([(0, 0), (1, 0), (0, 1)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['polygon']
```

## Related functions

[`viz.arrow`](viz.arrow.md) · [`viz.rectangle`](viz.rectangle.md) · [`viz.line`](viz.line.md) · [`viz.circle`](viz.circle.md) · [`viz.point`](viz.point.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
