# viz.sphere

> `viz.sphere(center=(0, 0, 0), radius=1, **options)`  
> A tessellated sphere.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.sphere((0, 0, 0), 1)]).spec.to_dict()['three']['nodes']]
```
```text
= ['sphere']
```

### Options

```python
n = viz.graphics3d([viz.sphere(center=(1, 2, 3), radius=2)]).spec.to_dict()['three']['nodes'][0]
(n['center'], n['radius'])
```
```text
= ([1.0, 2.0, 3.0], 2.0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `center` |  | `'(0, 0, 0)'` | center of the sphere |
| `radius` |  | `1` | radius of the sphere |

## Related functions

[`viz.arrow3d`](viz.arrow3d.md) · [`viz.cuboid`](viz.cuboid.md) · [`viz.line3d`](viz.line3d.md) · [`viz.cylinder`](viz.cylinder.md) · [`viz.point3d`](viz.point3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
