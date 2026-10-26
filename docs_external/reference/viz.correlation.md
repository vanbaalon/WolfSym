# viz.correlation

> `viz.correlation(columns, *, labels=None, **options)`  
> Correlation matrix of equal-length columns; constant columns are masked.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.correlation([[1, 2, 3, 4], [2, 1, 4, 3]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
fig = viz.correlation([[1, 2, 3], [2, 1, 3]], labels=['p', 'q'])
fig.spec.to_dict()['data_context']['labels']
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | column labels shown on both axes (default "1", "2", ...; a dict input supplies them) |

## Related functions

[`viz.joint_plot`](viz.joint_plot.md) · [`viz.bar`](viz.bar.md) · [`viz.kde2d`](viz.kde2d.md) · [`viz.pie`](viz.pie.md) · [`viz.hexbin`](viz.hexbin.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
