# viz.annotation

> `viz.annotation(label, target, *, position=None, offset=None, math=True, anchor='middle', placement='auto', head_size=10, target_gap=8, **options)`  
> A label and its arrow placed together; the arrow stays aimed at the target.

*Module:* `wolfsymb.viz`

## Details

- Place a label and its arrow together, keeping the arrow aimed at target.
- Coordinates use the containing frame; offset and arrow dimensions are pixels. An omitted position starts near target. Automatic layout may change the label position and arrow direction, but never the target.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.annotation('zero', (0, 0), position=(1, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['text']
```

### Options

```python
p = viz.annotation('peak', (1, 1), math=False, anchor='start', placement='fixed', offset=(5, 5), head_size=14, target_gap=2)
n = viz.graphics([p]).spec.to_dict()['scene'][0]
(n['anchor'], n['placement'], n['offset'], n['leader'])
```
```text
= ('start', 'fixed', [5, 5], {'head_size': 14, 'target': [1, 1], 'target_gap': 2})
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `position` |  | `None` | position of the label in the containing frame (default: the target, displaced by `offset`) |
| `offset` |  | `None` | displacement of the label in pixels (default (64, -48) when no position is given, else (0, 0)) |
| `math` |  | `True` | typeset the text as LaTeX math (False: plain text) |
| `anchor` |  | `'middle'` | horizontal anchor of the text at its position: "start", "middle" or "end" |
| `placement` |  | `'auto'` | "auto" (default) lets the layout move the label and turn the arrow (never the target); "fixed" keeps the label where it is |
| `head_size` |  | `10` | arrow head size in pixels (1 to 100) |
| `target_gap` |  | `8` | gap in pixels between the arrow tip and the target (0 to 100) |

## Related functions

[`viz.text`](viz.text.md) · [`viz.image`](viz.image.md) · [`viz.bezier`](viz.bezier.md) · [`viz.group`](viz.group.md) · [`viz.path`](viz.path.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
