# viz.clip_plane

> `viz.clip_plane(normal=(1, 0, 0), offset=0, *, enabled=True, clip=True, section=True, color='#d24f26')`  
> A clipping/section plane: keeps normal . position >= offset; sections intersect the original mesh.

*Module:* `wolfsymb.viz`

## Details

- Keep normal·world_position >= offset; sections intersect the original mesh.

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
| `normal` |  | `'(1, 0, 0)'` | normal of the plane (normalized); the kept half-space is normal . p >= offset |
| `offset` |  | `0` | offset of the plane along the normal |
| `enabled` |  | `True` | the plane is active when the figure opens (it can be toggled in the viewer) |
| `clip` |  | `True` | cut away the half-space normal . p < offset |
| `section` |  | `True` | draw the section where the plane cuts meshes |
| `color` |  | `'#d24f26'` | color of the section |

## Related functions

[`viz.light3d`](viz.light3d.md) · [`viz.point3d`](viz.point3d.md) · [`viz.camera3d`](viz.camera3d.md) · [`viz.line3d`](viz.line3d.md) · [`viz.scale3d`](viz.scale3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
