# viz.ecdf

> `viz.ecdf(values, *, weights=None, survival=False, **options)`  
> Empirical cumulative distribution: a right-continuous weighted step function.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.ecdf([1, 2, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'step')]
```

### Options

```python
fig = viz.ecdf([1, 2, 3], weights=[1, 2, 3], survival=True)
d = fig.spec.to_dict()['data_context']
(d['kind'], d['total_weight'])
```
```text
= ('survival', 6.0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` |  | `None` | nonnegative weights of the observations, one per value (default: 1 each; the total must be positive) |
| `survival` |  | `False` | plot the survival function 1 - F instead of the distribution F |

## Related functions

[`viz.histogram`](viz.histogram.md) · [`viz.survival`](viz.survival.md) · [`viz.kde`](viz.kde.md) · [`viz.rug`](viz.rug.md) · [`viz.box`](viz.box.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
