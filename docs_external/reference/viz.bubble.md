# viz.bubble

> `viz.bubble(points, **options)`  
> Bubble chart: rows (x, y, size) with radius proportional to the square root of the size.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.bubble([(0, 1, 3), (1, 2, 5)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'bubble')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
