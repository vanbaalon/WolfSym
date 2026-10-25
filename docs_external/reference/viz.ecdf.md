# viz.ecdf

> `viz.ecdf(values, *, weights=None, survival=False, **options)`  
> Empirical cumulative distribution: a right-continuous weighted step function.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.ecdf([1, 2, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'step')]
```

### Options

```python
fig = viz.ecdf([1, 2, 3], weights=[1, 2, 3], survival=True)
d = fig.spec.to_dict()['data_context']
(d['kind'], d['total_weight'])
```
```text
= ('survival', 6.0)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `weights` |  | `None` |  |
| `survival` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
