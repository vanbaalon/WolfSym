# viz.text

> `viz.text(label, position, *, math=True, offset=(0, 0), anchor='middle', placement=None, **options)`  
> Text at a position; `math=True` typesets LaTeX as vector paths.

*Module:* `wolfsymb.viz`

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
| `math` |  | `True` |  |
| `offset` |  | `'(0, 0)'` |  |
| `anchor` |  | `'middle'` |  |
| `placement` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
