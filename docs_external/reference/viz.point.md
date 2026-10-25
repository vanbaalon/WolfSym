# viz.point

> `viz.point(position, **options)`  
> A point marker (size is the marker radius).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.point((0, 0))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['point']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
