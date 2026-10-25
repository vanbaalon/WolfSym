# viz.group3d

> `viz.group3d(*children, **options)`  
> A group of 3D primitives with a hierarchical affine transform and metadata.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.group3d(viz.sphere(), transform=viz.translate3d(1, 0, 0))]).spec.to_dict()['three']['nodes']]
```
```text
= ['group']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
