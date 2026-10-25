# viz.light3d

> `viz.light3d(kind='directional', *, color='#ffffff', intensity=1, position=(3, -4, 6))`  
> An ambient, directional or point light in normalized scene units.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.light3d('point', position=(1, 1, 1))['kind']
```
```text
= point
```

### Options

```python
viz.light3d(kind='point', color='#ff0000', intensity=2)
```
```text
= {'kind': 'point', 'color': '#ff0000', 'intensity': 2.0, 'position': [3.0, -4.0, 6.0]}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `kind` |  | `'directional'` |  |
| `color` |  | `'#ffffff'` |  |
| `intensity` |  | `1` |  |
| `position` |  | `'(3, -4, 6)'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
