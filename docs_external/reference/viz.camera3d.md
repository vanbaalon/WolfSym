# viz.camera3d

> `viz.camera3d(*, projection='perspective', position=(3.2, -4.5, 3), target=(0, 0, 0), up=(0, 0, 1), zoom=1, fov=42)`  
> A typed perspective or orthographic camera (position, target, up, zoom, fov), in normalized scene units.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.camera3d(projection='orthographic')['projection']
```
```text
= orthographic
```

### Options

```python
viz.camera3d(position=(1, 2, 3), target=(0, 0, 1), up=(0, 1, 0), zoom=2, fov=30)
```
```text
= {'projection': 'perspective', 'position': [1.0, 2.0, 3.0], 'target': [0.0, 0.0, 1.0], 'up': [0.0, 1.0, 0.0], 'zoom': 2.0, 'fov': 30.0}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `projection` |  | `'perspective'` |  |
| `position` |  | `'(3.2, -4.5, 3)'` |  |
| `target` |  | `'(0, 0, 0)'` |  |
| `up` |  | `'(0, 0, 1)'` |  |
| `zoom` |  | `1` |  |
| `fov` |  | `42` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
