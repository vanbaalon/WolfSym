# viz.cylinder

> `viz.cylinder(start=(0, 0, -1), end=(0, 0, 1), radius=0.3, **options)`  
> A cylinder between two points.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cylinder()]).spec.to_dict()['three']['nodes']]
```
```text
= ['cylinder']
```

### Options

```python
viz.graphics3d([viz.cylinder(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['radius']
```
```text
= 0.5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `start` |  | `'(0, 0, -1)'` | center of the first end face |
| `end` |  | `'(0, 0, 1)'` | center of the second end face |
| `radius` |  | `0.3` | radius of the cylinder |

## Related functions

[`viz.cuboid`](viz.cuboid.md) · [`viz.cone`](viz.cone.md) · [`viz.sphere`](viz.sphere.md) · [`viz.polygon3d`](viz.polygon3d.md) · [`viz.arrow3d`](viz.arrow3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
