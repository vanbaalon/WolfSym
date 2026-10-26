# viz.arrow

> `viz.arrow(start, end, *, head_size=10, **options)`  
> A line with a filled arrowhead.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.arrow((0, 0), (1, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['arrow']
```

### Options

```python
viz.graphics([viz.arrow((0, 0), (1, 1), head_size=20)]).spec.to_dict()['scene'][0]['head_size']
```
```text
= 20
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `head_size` |  | `10` | arrow head size in pixels (1 to 100) |

## Related functions

[`viz.line`](viz.line.md) · [`viz.polygon`](viz.polygon.md) · [`viz.point`](viz.point.md) · [`viz.rectangle`](viz.rectangle.md) · [`viz.scale`](viz.scale.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
