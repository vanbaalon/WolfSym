# viz.hexbin

> `viz.hexbin(points, *, gridsize=20, weights=None, **options)`  
> Hexagonal binning of points.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.hexbin([(0, 0), (1, 1), (2, 1), (3, 3), (1, 2)])
len(fig.spec.to_dict()['scene'])
```
```text
= 5
```

### Options

```python
pts = [(0, 0), (1, 2), (2, 1), (3, 4)]
fig = viz.hexbin(pts, gridsize=5, weights=[1, 2, 3, 4])
d = fig.spec.to_dict()['data_context']
(d['total_weight'], round(d['hex_radius'], 3))
```
```text
= (10.0, 0.395)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `gridsize` |  | `20` |  |
| `weights` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
