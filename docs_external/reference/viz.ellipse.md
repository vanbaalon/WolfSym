# viz.ellipse

> `viz.ellipse(center, radii, **options)`  
> An exact ellipse with radii (rx, ry); shear and reflection by transform are supported.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.ellipse((0, 0), (2, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['ellipse']
```

## Related functions

[`viz.circle`](viz.circle.md) · [`viz.disk`](viz.disk.md) · [`viz.rectangle`](viz.rectangle.md) · [`viz.path`](viz.path.md) · [`viz.polygon`](viz.polygon.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
