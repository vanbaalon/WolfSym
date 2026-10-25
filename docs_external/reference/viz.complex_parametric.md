# viz.complex_parametric

> `viz.complex_parametric(expression, **options)`  
> The image of a real parameter interval under a complex expression, as a plane curve.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_parametric(exp(I*t), t=(t, 0, 6))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'complex')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
