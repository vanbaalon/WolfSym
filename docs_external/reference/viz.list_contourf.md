# viz.list_contourf

> `viz.list_contourf(values, **options)`  
> Filled contours of a supplied scalar grid.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_contourf([[0, 1, 2], [1, 2, 3], [2, 3, 4]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'contourf')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
