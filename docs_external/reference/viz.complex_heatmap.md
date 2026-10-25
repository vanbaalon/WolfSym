# viz.complex_heatmap

> `viz.complex_heatmap(values, *, x=None, y=None, component='abs', domain_coloring=True, **options)`  
> Domain coloring of a supplied grid of complex numbers.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'domain-color')]
```

### Options

```python
fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]], x=[0, 1, 2], y=[0, 1, 2], component='arg', domain_coloring=False)
p = fig.spec.to_dict()['plots'][0]
(p['component'], p['grid_domain'])
```
```text
= ('arg', [0, 2, 0, 2])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |
| `y` |  | `None` |  |
| `component` |  | `'abs'` |  |
| `domain_coloring` |  | `True` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
