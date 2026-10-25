# viz.residual

> `viz.residual(observed, predicted, **options)`  
> Residual plot: observed minus predicted against predicted.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.residual([1, 2, 3], [1.1, 1.9, 3.2])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
