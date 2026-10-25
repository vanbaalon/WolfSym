# viz.line3d

> `viz.line3d(points, **options)`  
> A 3D polyline.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.line3d([(0, 0, 0), (1, 1, 1)])]).spec.to_dict()['three']['nodes']]
```
```text
= ['line']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
