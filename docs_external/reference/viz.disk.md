# viz.disk

> `viz.disk(center, radius=1, **options)`  
> A filled disk (the interior of a circle) with a center and a radius.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.disk((0, 0), 1)], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['disk']
```

### Options

```python
viz.graphics([viz.disk((0, 0), radius=3)]).spec.to_dict()['scene'][0]['radii']
```
```text
= [3, 3]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `radius` |  | `1` | radius in the units of the coordinate frame (positive) |

## Related functions

[`viz.ellipse`](viz.ellipse.md) · [`viz.path`](viz.path.md) · [`viz.circle`](viz.circle.md) · [`viz.bezier`](viz.bezier.md) · [`viz.rectangle`](viz.rectangle.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
