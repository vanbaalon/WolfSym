# viz.arrow3d

> `viz.arrow3d(start, end, **options)`  
> A line shaft with a cone head.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.arrow3d((0, 0, 0), (1, 1, 1))]).spec.to_dict()['three']['nodes']]
```
```text
= ['arrow']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
