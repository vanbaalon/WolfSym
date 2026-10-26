# viz.camera3d

> `viz.camera3d(*, projection='perspective', position=(3.2, -4.5, 3), target=(0, 0, 0), up=(0, 0, 1), zoom=1, fov=42)`  
> A typed perspective or orthographic camera (position, target, up, zoom, fov), in normalized scene units.

*Module:* `wolfsymb.viz`

## Details

- Camera position/target use normalized scene units; z points up by default.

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
| `projection` |  | `'perspective'` | "perspective" or "orthographic" |
| `position` |  | `'(3.2, -4.5, 3)'` | camera position in normalized scene units |
| `target` |  | `'(0, 0, 0)'` | the point the camera looks at |
| `up` |  | `'(0, 0, 1)'` | the up direction of the view (default: +z) |
| `zoom` |  | `1` | zoom factor (1: the scene fits the view) |
| `fov` |  | `42` | vertical field of view in degrees (perspective projection) |

## Related functions

[`viz.scale3d`](viz.scale3d.md) · [`viz.light3d`](viz.light3d.md) · [`viz.rotate3d`](viz.rotate3d.md) · [`viz.clip_plane`](viz.clip_plane.md) · [`viz.translate3d`](viz.translate3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
