# viz.pp

> `viz.pp(values, reference=None, *, model='normal', **options)`  
> Probability-probability plot against a reference sample or a standard normal model.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.pp([1, 2, 2, 3, 5])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.pp([1, 2, 3, 4], reference=[1, 2, 3, 5], model='normal')
fig.spec.to_dict()['data_context']['reference_count']
```
```text
= 4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reference` |  | `None` | reference observations whose empirical distribution is compared (default: the standard normal model) |
| `model` |  | `'normal'` | "normal", the only model, used when no reference is given |

## Related functions

[`viz.qq`](viz.qq.md) · [`viz.residual`](viz.residual.md) · [`viz.quantile`](viz.quantile.md) · [`viz.covariance_ellipse`](viz.covariance_ellipse.md) · [`viz.violin`](viz.violin.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
