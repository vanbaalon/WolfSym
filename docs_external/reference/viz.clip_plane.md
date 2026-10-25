# viz.clip_plane

> `viz.clip_plane(normal=(1, 0, 0), offset=0, *, enabled=True, clip=True, section=True, color='#d24f26')`  
> A clipping/section plane: keeps normal . position >= offset; sections intersect the original mesh.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.clip_plane((1, 0, 0), 0)['offset']
```
```text
= 0.0
```

### Options

```python
viz.clip_plane(normal=(0, 0, 1), offset=0.5, enabled=False, clip=False, section=False, color='#0000ff')
```
```text
= {'normal': [0.0, 0.0, 1.0], 'offset': 0.5, 'enabled': False, 'clip': False, 'section': False, 'color': '#0000ff'}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `normal` |  | `'(1, 0, 0)'` |  |
| `offset` |  | `0` |  |
| `enabled` |  | `True` |  |
| `clip` |  | `True` |  |
| `section` |  | `True` |  |
| `color` |  | `'#d24f26'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
