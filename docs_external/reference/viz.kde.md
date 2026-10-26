# viz.kde

> `viz.kde(values, weights=None, bandwidth=None)`  
> a Gaussian kernel density estimate.

*Module:* `wolfsymb.viz`

## Details

- Gaussian kernels; without `bandwidth` the Silverman rule with the effective sample size is used and recorded. At most 2.5 million kernel terms.

## Examples

### Basic examples

```python
fig = viz.kde([1, 2, 2, 3, 3, 3, 4])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'line')]
```

### Options

```python
fig = viz.kde([1, 2, 2, 3], weights=[1, 2, 3, 4], bandwidth=0.2)
d = fig.spec.to_dict()['data_context']
(d['bandwidth'], d['total_weight'])
```
```text
= (0.2, 10.0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` |  | `None` | nonnegative weights of the observations, one per value (default: 1 each; the total must be positive) |
| `bandwidth` |  | `None` | Gaussian kernel bandwidth (default: Silverman's rule 1.06 sigma n^(-1/5) with the effective sample size) |

## Related functions

[`viz.histogram`](viz.histogram.md) · [`viz.violin`](viz.violin.md) · [`viz.kde2d`](viz.kde2d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
