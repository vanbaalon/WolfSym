# viz.point

> `viz.point(position, **options)`  
> A point marker (size is the marker radius).

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.point((0, 0))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['point']
```

## Related functions

[`viz.scale`](viz.scale.md) · [`viz.line`](viz.line.md) · [`viz.rotate`](viz.rotate.md) · [`viz.arrow`](viz.arrow.md) · [`viz.translate`](viz.translate.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
