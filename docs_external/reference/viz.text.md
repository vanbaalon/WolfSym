# viz.text

> `viz.text(label, position, *, math=True, offset=(0, 0), anchor='middle', placement=None, **options)`  
> Text at a position; `math=True` typesets LaTeX as vector paths.

*Module:* `wolfsymb.viz`

## Details

- Every 2D primitive takes the style options `stroke`, `fill`, `width`, `opacity`, `dash`, `linecap`, `linejoin`, `size`, `font_size` (or `style=viz.style(...)`), and `id`, `name`, `transform` (a `viz.Transform`), `coordinates` ("inherit", "data", "panel" or "pixel"), `clip` (xmin, ymin, xmax, ymax) and `metadata` (a JSON object). Show primitives with `viz.graphics([...])` or add them to a figure with `fig.with_primitives(...)`.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.text(r'\alpha_1', (0, 0))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['text']
```

### Options

```python
p = viz.text('x', (0, 0), math=False, anchor='start', placement='fixed', offset=(5, 5))
n = viz.graphics([p]).spec.to_dict()['scene'][0]
(n['math'], n['anchor'], n['placement'], n['offset'])
```
```text
= (False, 'start', 'fixed', [5, 5])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `math` |  | `True` | typeset the text as LaTeX math (False: plain text) |
| `offset` |  | `'(0, 0)'` | displacement of the text from its position, in pixels (x, y) |
| `anchor` |  | `'middle'` | horizontal anchor of the text at its position: "start", "middle" or "end" |
| `placement` |  | `None` | "auto" lets the label layout move the text to avoid collisions, "fixed" keeps it; None (default) records nothing, which the renderer treats as "auto" |

## Related functions

[`viz.bezier`](viz.bezier.md) · [`viz.annotation`](viz.annotation.md) · [`viz.path`](viz.path.md) · [`viz.image`](viz.image.md) · [`viz.disk`](viz.disk.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
