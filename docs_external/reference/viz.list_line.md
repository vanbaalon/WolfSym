# viz.list_line

> `viz.list_line(points)`  
> the points joined by a line.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_line([(0, 1), (1, 3), (2, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

## Related functions

[`viz.list_plot`](viz.list_plot.md) · [`viz.step`](viz.step.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
