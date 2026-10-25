# viz.histogram2d

> `viz.histogram2d(points, *, bins=16, weights=None, normalization='count', xrange=None, yrange=None, **options)`  
> Two-dimensional histogram of points; counts are checked to be conserved.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.histogram2d([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)], bins=2)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.histogram2d(pts, bins=2, normalization='probability', weights=[1, 2, 3, 4], xrange=(-1, 4), yrange=(-1, 5))
fig.spec.to_dict()['data_context'].get('normalization')
```
```text
= probability
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bins` |  | `16` |  |
| `weights` |  | `None` |  |
| `normalization` |  | `'count'` |  |
| `xrange` |  | `None` |  |
| `yrange` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
