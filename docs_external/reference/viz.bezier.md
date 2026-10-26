# viz.bezier

> `viz.bezier(points, **options)`  
> A quadratic (3 points) or cubic (4 points) Bezier curve.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.bezier([(0, 0), (1, 2), (2, 0)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['path']
```

## Related functions

[`viz.path`](viz.path.md) · [`viz.text`](viz.text.md) · [`viz.disk`](viz.disk.md) · [`viz.annotation`](viz.annotation.md) · [`viz.ellipse`](viz.ellipse.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
