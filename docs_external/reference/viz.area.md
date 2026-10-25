# viz.area

> `viz.area(points)`  
> the region between a line through the points and a baseline.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.area([(0, 1), (1, 3), (2, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'area')]
```

## Related functions

[`viz.list_line`](viz.list_line.md) · [`viz.stacked_area`](viz.stacked_area.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
