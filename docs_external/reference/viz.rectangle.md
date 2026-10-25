# viz.rectangle

> `viz.rectangle(lower, upper, **options)`  
> A rectangle from two opposite corners.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.rectangle((0, 0), (2, 1))], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['rectangle']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
