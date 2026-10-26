# viz.survival

> `viz.survival(values, **options)`  
> Empirical survival function, `ecdf(..., survival=True)`.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.survival([1, 2, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'step')]
```

## Related functions

[`viz.ecdf`](viz.ecdf.md) · [`viz.kde`](viz.kde.md) · [`viz.histogram`](viz.histogram.md) · [`viz.rug`](viz.rug.md) · [`viz.box`](viz.box.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
