# viz.band

> `viz.band(rows)`  
> a band through rows (x, lower, upper).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.band([(0, 1, 2), (1, 2, 4), (2, 1, 3)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'band')]
```

## Related functions

[`viz.errorbar`](viz.errorbar.md) · [`viz.fill_between`](viz.fill_between.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
