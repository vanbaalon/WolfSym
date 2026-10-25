# viz.graphics

> `viz.graphics(primitives, x=(-1, 1), y=(-1, 1), aspect="equal")`  
> a 2D scene from primitives.

*Module:* `wolfsymb.viz`

## Details

- Primitives (`point`, `line`, `arrow`, `polygon`, `rectangle`, `circle`, `ellipse`, `disk`, `bezier`, `path`, `text`, `annotation`, `image`, `group`) are immutable values; reusing one makes distinct instances. Common options: `name`, `id`, `metadata`, `style=viz.style(...)`, `transform=`, `clip=`, `coordinates='data'|'panel'|'pixel'`. Bounds: 512 nodes, depth 16, 16 384 coordinates, 1 MB.
- `fig.with_primitives(...)` adds annotations to a curve figure without changing it.

## Examples

### Basic examples

```python
scene = viz.graphics([viz.circle((0, 0), 1, stroke='#3067c9'), viz.point((0, 0))], x=(-2, 2), y=(-2, 2))
[s['kind'] for s in scene.spec.to_dict()['scene']]
```
```text
= ['circle', 'point']
```

### Options

```python
fig = viz.graphics([viz.circle((0, 0))], title='T', xlabel='a', ylabel='b', width=400, height=300, theme='dark')
d = fig.spec.to_dict()
(d['title'], d['xlabel'], d['ylabel'], (d['width'], d['height']), d['theme'])
```
```text
= ('T', 'a', 'b', (400, 300), 'dark')
```

```python
fig = viz.graphics([viz.circle((0, 0))], axes=False, aspect='auto', clip_to_view=False)
d = fig.spec.to_dict()
(d['axes'], d['aspect'], d['clip_to_view'])
```
```text
= (False, 'auto', False)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(-1, 1)'` |  |
| `y` |  | `'(-1, 1)'` |  |
| `title` |  | `''` |  |
| `xlabel` |  | `'x'` |  |
| `ylabel` |  | `'y'` |  |
| `width` |  | `840` |  |
| `height` |  | `500` |  |
| `theme` |  | `'paper'` |  |
| `axes` |  | `True` |  |
| `aspect` |  | `'equal'` |  |
| `clip_to_view` |  | `True` |  |

## Related functions

[`viz.graphics3d`](viz.graphics3d.md) · [`viz.group`](viz.group.md) · [`viz.annotation`](viz.annotation.md) · [`viz.style`](viz.style.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
