# viz.region

> `viz.region(condition, x=(lo, hi), y=(lo, hi), hatch=False)`  
> the region where a condition holds.

*Module:* `wolfsymb.viz`

## Details

- Conditions are built with `viz.lt`, `le`, `gt`, `ge`, `eq` (native predicates) and combined with `&`, `|`, `~` or `and_`, `or_`, `not_`. Inclusive and equality boundaries are solid, strict ones dashed; `hatch=True` hatches. The fill is a sampled raster: it does not claim an exact set.

## Examples

### Basic examples

```python
fig = viz.region(viz.lt(x*x + y*y, 1), x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'region')]
```

```python
annulus = viz.gt(x*x + y*y, 1) & viz.le(x*x + y*y, 4)
fig = viz.region(annulus, x=(-3, 3), y=(-3, 3), hatch=True)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'region')]
```

## Related functions

[`viz.implicit`](viz.implicit.md) · [`viz.lt`](viz.lt.md) · [`viz.density`](viz.density.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
