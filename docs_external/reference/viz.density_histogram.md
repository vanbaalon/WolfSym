# viz.density_histogram

> `viz.density_histogram(points, **options)`  
> Two-dimensional histogram normalized to a density.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.density_histogram([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)], bins=2)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
