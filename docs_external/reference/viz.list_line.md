# viz.list_line

> `viz.list_line(points)`  
> the points joined by a line.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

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
