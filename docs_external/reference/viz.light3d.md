# viz.light3d

> `viz.light3d(kind='directional', *, color='#ffffff', intensity=1, position=(3, -4, 6))`  
> An ambient, directional or point light in normalized scene units.

*Module:* `wolfsymb.viz`

## Details

- Declarative ambient, directional or point light in normalized scene units.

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
| `kind` |  | `'directional'` | "ambient", "directional" or "point" |
| `color` |  | `'#ffffff'` | light color |
| `intensity` |  | `1` | intensity factor |
| `position` |  | `'(3, -4, 6)'` | position of a point light, or the point a directional light shines from, in normalized scene units |

## Related functions

[`viz.camera3d`](viz.camera3d.md) · [`viz.clip_plane`](viz.clip_plane.md) · [`viz.scale3d`](viz.scale3d.md) · [`viz.point3d`](viz.point3d.md) · [`viz.rotate3d`](viz.rotate3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
