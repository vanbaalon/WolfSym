# viz.bubble

> `viz.bubble(points, **options)`  
> Bubble chart: rows (x, y, size) with radius proportional to the square root of the size.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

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

## Related functions

[`viz.area`](viz.area.md) · [`viz.band`](viz.band.md) · [`viz.stem`](viz.stem.md) · [`viz.errorbar`](viz.errorbar.md) · [`viz.step`](viz.step.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
