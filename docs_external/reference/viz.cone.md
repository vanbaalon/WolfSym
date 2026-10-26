# viz.cone

> `viz.cone(start=(0, 0, -1), end=(0, 0, 1), radius=0.5, **options)`  
> A cone from base to apex.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cone()]).spec.to_dict()['three']['nodes']]
```
```text
= ['cone']
```

### Options

```python
viz.graphics3d([viz.cone(start=(0, 0, 0), end=(0, 0, 2), radius=0.5)]).spec.to_dict()['three']['nodes'][0]['points']
```
```text
= [[0.0, 0.0, 0.0], [0.0, 0.0, 2.0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `start` |  | `'(0, 0, -1)'` | start point of the axis |
| `end` |  | `'(0, 0, 1)'` | end point of the axis |
| `radius` |  | `0.5` | radius of the cone |

## Related functions

[`viz.cylinder`](viz.cylinder.md) · [`viz.polygon3d`](viz.polygon3d.md) · [`viz.cuboid`](viz.cuboid.md) · [`viz.text3d`](viz.text3d.md) · [`viz.sphere`](viz.sphere.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
