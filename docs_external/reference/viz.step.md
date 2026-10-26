# viz.step

> `viz.step(points)`  
> a step function: the previous y until the next x.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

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
