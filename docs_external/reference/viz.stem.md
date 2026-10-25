# viz.stem

> `viz.stem(points)`  
> vertical stems from a baseline to each point.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.stem([(0, 1), (1, 3), (2, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'stem')]
```

## Related functions

[`viz.list_plot`](viz.list_plot.md) · [`viz.step`](viz.step.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
