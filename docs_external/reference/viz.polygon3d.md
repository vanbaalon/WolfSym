# viz.polygon3d

> `viz.polygon3d(points, **options)`  
> A planar polygon (boundary triangulation; use `mesh` for explicit triangles).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.polygon3d([(0, 0, 0), (1, 0, 0), (0, 1, 0)])]).spec.to_dict()['three']['nodes']]
```
```text
= ['polygon']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
