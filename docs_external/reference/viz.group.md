# viz.group

> `viz.group(primitives, **options)`  
> A group of primitives sharing style, transform and clip.

*Module:* `wolfsymb.viz`

## Details

- Children inherit the group's style, transform, clip and coordinate frame. Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.group([viz.point((0, 0)), viz.circle((0, 0), 1)], transform=viz.translate(1, 0))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['group']
```

## Related functions

[`viz.image`](viz.image.md) · [`viz.annotation`](viz.annotation.md) · [`viz.text`](viz.text.md) · [`viz.bezier`](viz.bezier.md) · [`viz.path`](viz.path.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
