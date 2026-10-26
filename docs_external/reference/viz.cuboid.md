# viz.cuboid

> `viz.cuboid(lower=(0, 0, 0), upper=(1, 1, 1), **options)`  
> A box from two opposite corners.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.cuboid()]).spec.to_dict()['three']['nodes']]
```
```text
= ['box']
```

### Options

```python
n = viz.graphics3d([viz.cuboid(lower=(0, 0, 0), upper=(2, 3, 4))]).spec.to_dict()['three']['nodes'][0]
(n['lower'], n['upper'])
```
```text
= ([0.0, 0.0, 0.0], [2.0, 3.0, 4.0])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `lower` |  | `'(0, 0, 0)'` | corner with the smallest coordinates |
| `upper` |  | `'(1, 1, 1)'` | corner with the largest coordinates |

## Related functions

[`viz.sphere`](viz.sphere.md) · [`viz.cylinder`](viz.cylinder.md) · [`viz.arrow3d`](viz.arrow3d.md) · [`viz.cone`](viz.cone.md) · [`viz.line3d`](viz.line3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
