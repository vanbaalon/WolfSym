# viz.pp

> `viz.pp(values, reference=None, *, model='normal', **options)`  
> Probability-probability plot against a reference sample or a standard normal model.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.pp([1, 2, 2, 3, 5])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.pp([1, 2, 3, 4], reference=[1, 2, 3, 5], model='normal')
fig.spec.to_dict()['data_context']['reference_count']
```
```text
= 4
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reference` |  | `None` |  |
| `model` |  | `'normal'` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
