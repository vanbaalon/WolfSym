# viz.step

> `viz.step(points)`  
> a step function: the previous y until the next x.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.step([(0, 1), (1, 3), (2, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'step')]
```

## Related functions

[`viz.list_line`](viz.list_line.md) · [`viz.stem`](viz.stem.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
