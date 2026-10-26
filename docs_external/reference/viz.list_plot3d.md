# viz.list_plot3d

> `viz.list_plot3d(points, ids=None)`  
> supplied 3D points with stable row identities.

*Module:* `wolfsymb.viz`

## Details

- Points are (x, y, z); `name`, `label`, `color`, `opacity`, `size`, `metadata` and `transform` style the point cloud, the other options go to `viz.graphics3d`.

## Examples

### Basic examples

```python
fig = viz.list_plot3d([(0, 0, 0), (1, 0, 1), (0, 1, 2)])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['points']
```

### Options

```python
fig = viz.list_plot3d([(0, 0, 0), (1, 0, 1), (0, 1, 1)], ids=['a', 'b', 'c'])
fig.spec.to_dict()['three']['nodes'][0]['ids']
```
```text
= ['a', 'b', 'c']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `ids` |  | `None` | point identities, one per point (default "0", "1", ...) |

## Related functions

[`viz.mesh`](viz.mesh.md) · [`viz.point3d`](viz.point3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
