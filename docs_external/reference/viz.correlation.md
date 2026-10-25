# viz.correlation

> `viz.correlation(columns, *, labels=None, **options)`  
> Correlation matrix of equal-length columns; constant columns are masked.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.correlation([[1, 2, 3, 4], [2, 1, 4, 3]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
fig = viz.correlation([[1, 2, 3], [2, 1, 3]], labels=['p', 'q'])
fig.spec.to_dict()['data_context']['labels']
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
