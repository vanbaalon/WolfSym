# viz.complex_contour

> `viz.complex_contour(expression, *, component='abs', **options)`  
> Contours of a component of a complex function.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_contour(z*z, x=(-2, 2), y=(-2, 2), component='re')
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'contour')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `component` |  | `'abs'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
