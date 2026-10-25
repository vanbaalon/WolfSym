# viz.Style

> `viz.Style(stroke: 'str | None' = None, fill: 'str | None' = None, width: 'float | None' = None, opacity: 'float | None' = None, dash: 'tuple | None' = None, ...)`  
> A partial drawing style (stroke, fill, width, opacity, dash, ...); unspecified properties inherit from the group.

*Module:* `wolfsymb.viz`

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
| `stroke` | str \| None | `None` |  |
| `fill` | str \| None | `None` |  |
| `width` | float \| None | `None` |  |
| `opacity` | float \| None | `None` |  |
| `dash` | tuple \| None | `None` |  |
| `linecap` | str \| None | `None` |  |
| `linejoin` | str \| None | `None` |  |
| `size` | float \| None | `None` |  |
| `font_size` | float \| None | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
