# viz.stacked_area

> `viz.stacked_area(series, *, x=None, normalize=False, **options)`  
> Stacked areas of equal-length nonnegative series (`normalize=True` for column fractions).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.stacked_area([[1, 2, 3], [2, 1, 2]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'band'), ('series', 'band')]
```

### Options

```python
fig = viz.stacked_area([[1, 2], [2, 3]], x=[0, 1], normalize=True)
fig.spec.to_dict()['plots'][-1]['data']
```
```text
= [[0.0, 0.3333333333333333, 1.0], [1.0, 0.4, 1.0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` |  |
| `normalize` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
