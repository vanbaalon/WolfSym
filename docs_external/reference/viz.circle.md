# viz.circle

> `viz.circle(center, radius=1, **options)`  
> An exact circle (the boundary).

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.circle((0, 0), 1)], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['circle']
```

### Options

```python
viz.graphics([viz.circle((0, 0), radius=3)]).spec.to_dict()['scene'][0]['radii']
```
```text
= [3, 3]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radius` |  | `1` | radius in the units of the coordinate frame (positive) |

## Related functions

[`viz.rectangle`](viz.rectangle.md) · [`viz.ellipse`](viz.ellipse.md) · [`viz.polygon`](viz.polygon.md) · [`viz.disk`](viz.disk.md) · [`viz.arrow`](viz.arrow.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
