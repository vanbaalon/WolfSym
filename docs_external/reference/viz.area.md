# viz.area

> `viz.area(points)`  
> the region between a line through the points and a baseline.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks). The area is filled down to `baseline`.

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
