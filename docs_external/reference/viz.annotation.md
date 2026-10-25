# viz.annotation

> `viz.annotation(label, target, *, position=None, offset=None, math=True, anchor='middle', placement='auto', head_size=10, target_gap=8, **options)`  
> A label and its arrow placed together; the arrow stays aimed at the target.

*Module:* `wolfsymb.viz`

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
| `position` |  | `None` |  |
| `offset` |  | `None` |  |
| `math` |  | `True` |  |
| `anchor` |  | `'middle'` |  |
| `placement` |  | `'auto'` |  |
| `head_size` |  | `10` |  |
| `target_gap` |  | `8` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
