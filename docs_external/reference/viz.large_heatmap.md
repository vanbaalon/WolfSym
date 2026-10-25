# viz.large_heatmap

> `viz.large_heatmap(values, *, x=(0, 1), y=(0, 1), colors='viridis', color_range=None, **options)`  
> A finite regular grid (up to 1024 x 1024) with semantic zoom: tiles carry exact source-cell means and counts.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.large_heatmap([[1, 2], [3, 4]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
fig = viz.large_heatmap([[1, 2], [3, 4]], x=(0, 3), y=(0, 3), colors='heat', color_range=(0, 20))
d = fig.spec.to_dict()
(d['domain'], d['yrange'], d['plots'][0]['color_scale']['domain'])
```
```text
= ([0, 3], [0, 3], [0, 20])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(0, 1)'` |  |
| `y` |  | `'(0, 1)'` |  |
| `colors` |  | `'viridis'` |  |
| `color_range` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
