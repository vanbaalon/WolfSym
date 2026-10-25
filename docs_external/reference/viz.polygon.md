# viz.polygon

> `viz.polygon(points, **options)`  
> A closed polygon, optionally filled.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.polygon([(0, 0), (1, 0), (0, 1)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['polygon']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
