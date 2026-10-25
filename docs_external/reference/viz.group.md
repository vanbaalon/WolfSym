# viz.group

> `viz.group(primitives, **options)`  
> A group of primitives sharing style, transform and clip.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.group([viz.point((0, 0)), viz.circle((0, 0), 1)], transform=viz.translate(1, 0))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['group']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
