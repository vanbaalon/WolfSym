# viz.survival

> `viz.survival(values, **options)`  
> Empirical survival function, `ecdf(..., survival=True)`.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.survival([1, 2, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'step')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
