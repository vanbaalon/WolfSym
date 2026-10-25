# viz.bezier

> `viz.bezier(points, **options)`  
> A quadratic (3 points) or cubic (4 points) Bezier curve.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.bezier([(0, 0), (1, 2), (2, 0)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['path']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
