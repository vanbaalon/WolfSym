# viz.text3d

> `viz.text3d(text, position, *, math=True, occlude=True, font_size=15, **options)`  
> Text (plain or TeX) projected from a world-space anchor.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.text3d('a', (0, 0, 0))]).spec.to_dict()['three']['nodes']]
```
```text
= ['text']
```

### Options

```python
n = viz.graphics3d([viz.text3d('x', (0, 0, 0), math=False, occlude=False, font_size=20)]).spec.to_dict()['three']['nodes'][0]
(n['math'], n['occlude'], n['font_size'])
```
```text
= (False, False, 20)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `math` |  | `True` |  |
| `occlude` |  | `True` |  |
| `font_size` |  | `15` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
