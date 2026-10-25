# viz.ellipse

> `viz.ellipse(center, radii, **options)`  
> An exact ellipse with radii (rx, ry); shear and reflection by transform are supported.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.ellipse((0, 0), (2, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['ellipse']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
