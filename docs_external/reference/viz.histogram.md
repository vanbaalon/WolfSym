# viz.histogram

> `viz.histogram(values, bins=16, weights=None, normalization="count", range=None)`  
> a histogram of the sample.
>
> `viz.histogram(values, bins=[e0, e1, ...])`  
> explicit bin edges.

*Module:* `wolfsymb.viz`

## Details

- Bins are left-closed and right-open, the last includes its right edge; mass outside `range` is recorded (`excluded_weight`). `normalization` is `count`, `probability` or `density`; weights are nonnegative. The preprocessing happens when the figure is created: zooming does not rebin.

## Examples

### Basic examples

```python
fig = viz.histogram([1, 2, 2, 3, 3, 3], bins=3)
fig.spec.to_dict()['data_context']['counts']
```
```text
= [1.0, 2.0, 3.0]
```

```python
fig = viz.histogram([1, 2, 2, 3, 3, 3], bins=3, normalization='probability')
fig.spec.to_dict()['data_context']['heights']
```
```text
= [0.16666666666666666, 0.3333333333333333, 0.5]
```

### Options

```python
fig = viz.histogram([1, 2, 2, 3], bins=4, range=(0, 4), weights=[1, 2, 3, 4], color='#ff0000')
d = fig.spec.to_dict()['data_context']
(d['edges'], d['counts'])
```
```text
= ([0.0, 1.0, 2.0, 3.0, 4.0], [0.0, 1.0, 5.0, 4.0])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bins` |  | `16` | number of equal bins (1 to 128) or a list of 2 to 129 increasing edges |
| `weights` |  | `None` | nonnegative weights of the observations, one per value (default: 1 each; the total must be positive) |
| `normalization` |  | `'count'` | "count" (default), "probability" (heights sum to 1) or "density" (areas sum to 1) |
| `range` |  | `None` | (lo, hi) of the bins (default: the data range); observations outside are reported as excluded weight |
| `color` |  | `'#3067c9'` | fill color of the bars |

## Related functions

[`viz.ecdf`](viz.ecdf.md) · [`viz.kde`](viz.kde.md) · [`viz.histogram2d`](viz.histogram2d.md) · [`viz.bar`](viz.bar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
