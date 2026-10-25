# viz.complex_density

> `viz.complex_density(expression, *, component='abs', **options)`  
> A real component (`re`, `im`, `abs`, `logabs`, `arg`) of a complex function as a density plot.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_density(z*z, x=(-2, 2), y=(-2, 2), component='re')
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `component` |  | `'abs'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
