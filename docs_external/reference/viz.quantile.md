# viz.quantile

> `viz.quantile(values, **options)`  
> Quantile plot: sorted values against (i + 1/2)/n.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.quantile([1, 2, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

## Related functions

[`viz.violin`](viz.violin.md) · [`viz.qq`](viz.qq.md) · [`viz.box`](viz.box.md) · [`viz.pp`](viz.pp.md) · [`viz.rug`](viz.rug.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
