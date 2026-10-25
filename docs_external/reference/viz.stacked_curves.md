# viz.stacked_curves

> `viz.stacked_curves(expressions, *, x, variable=None, parameters=None, **options)`  
> Cumulative analytic ribbons of several expressions, resampled from the retained programs.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.stacked_curves([x, x*x], x=(0, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'fill-between'), ('parametric', 'fill-between')]
```

### Options

```python
fig = viz.stacked_curves([a*x, x*x], variable=x, x=(0, 1), parameters={a: viz.slider(0, 2, value=1)})
[i['name'] for i in fig.spec.to_dict()['inputs']]
```
```text
= ['x', 'a']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable the operation acts in |
| `parameters` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
