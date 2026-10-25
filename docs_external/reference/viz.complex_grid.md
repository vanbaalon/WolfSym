# viz.complex_grid

> `viz.complex_grid(expression, **options)`  
> The image of the rectangular coordinate grid under a complex function.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_grid(z*z, x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'complex-grid')]
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
