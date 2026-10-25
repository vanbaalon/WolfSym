# viz.line

> `viz.line(points, **options)`  
> An open polyline through the points.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.line([(0, 0), (1, 1)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['line']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
