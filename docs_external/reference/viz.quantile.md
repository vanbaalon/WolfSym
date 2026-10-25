# viz.quantile

> `viz.quantile(values, **options)`  
> Quantile plot: sorted values against (i + 1/2)/n.

*Module:* `wolfsymb.viz`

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

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
