# viz.stream_density

> `viz.stream_density(expressions, **options)`  
> Stream-density view of a planar field: the speed raster with trajectories on top.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.stream_density([-y, x], x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('vector', 'stream-density')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
