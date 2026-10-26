# viz.Style

> `viz.Style(stroke: 'str | None' = None, fill: 'str | None' = None, width: 'float | None' = None, opacity: 'float | None' = None, dash: 'tuple | None' = None, ...)`  
> A partial drawing style (stroke, fill, width, opacity, dash, ...); unspecified properties inherit from the group.

*Module:* `wolfsymb.viz`

## Details

- Partial style; unspecified properties inherit from the containing group.

## Examples

### Basic examples

```python
viz.style(stroke='#b94d31', width=2).width
```
```text
= 2
```

### Options

```python
s = viz.Style(stroke='#ff0000', fill='#00ff00', opacity=0.5, dash=(4, 2), linecap='round', linejoin='bevel')
s.to_dict()
```
```text
= {'stroke': '#ff0000', 'fill': '#00ff00', 'opacity': 0.5, 'dash': [4, 2], 'linecap': 'round', 'linejoin': 'bevel'}
```

```python
viz.Style(size=6, font_size=14).to_dict()
```
```text
= {'size': 6, 'font_size': 14}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `stroke` | str \| None | `None` | stroke color: a hexadecimal (#rgb, #rrggbb, #rrggbbaa) or named color |
| `fill` | str \| None | `None` | fill color: a hexadecimal or named color ("none" for no fill) |
| `width` | float \| None | `None` | stroke width in pixels (0 to 100) |
| `opacity` | float \| None | `None` | opacity from 0 (transparent) to 1 |
| `dash` | tuple \| None | `None` | dash pattern: 1 to 16 nonnegative lengths in pixels, at least one positive |
| `linecap` | str \| None | `None` | line ends: "butt", "round" or "square" |
| `linejoin` | str \| None | `None` | line joins: "round", "miter" or "bevel" |
| `size` | float \| None | `None` | marker size of points in pixels (positive) |
| `font_size` | float \| None | `None` | font size of text in pixels (positive, at most 160) |

## Related functions

[`viz.Primitive`](viz.Primitive.md) · [`viz.style`](viz.style.md) · [`viz.graphics`](viz.graphics.md) · [`viz.Transform`](viz.Transform.md) · [`viz.translate`](viz.translate.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
