# viz.mesh

> `viz.mesh(vertices, faces, ids=None)`  
> an indexed triangle mesh.

*Module:* `wolfsymb.viz`

## Details

- Faces are triples of distinct valid vertex indices; optional `ids` identify faces for picking.

## Examples

### Basic examples

```python
fig = viz.mesh([(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 2)])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['mesh']
```

### Options

```python
fig = viz.mesh([(0, 0, 0), (1, 0, 0), (0, 1, 0)], [(0, 1, 2)], ids=['tri'])
fig.spec.to_dict()['three']['nodes'][0]['ids']
```
```text
= ['tri']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `ids` |  | `None` | face identities, one per face (default "0", "1", ...) |

## Related functions

[`viz.list_plot3d`](viz.list_plot3d.md) · [`viz.surface`](viz.surface.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
