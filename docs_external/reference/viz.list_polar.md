# viz.list_polar

> `viz.list_polar(points, *, degrees=False, **options)`  
> Polar plot of supplied (angle, radius) data; `degrees=True` for degrees.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_polar([(0, 1), (1.5, 2)])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.list_polar([(1, 0), (2, 90)], degrees=True)
fig.spec.to_dict()['data_context']['angular_unit']
```
```text
= degrees
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `degrees` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
