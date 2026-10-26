# viz.heatmap

> `viz.heatmap(values, x=None, y=None, colors="viridis")`  
> a grid of colored cells.

*Module:* `wolfsymb.viz`

## Details

- `x` and `y` give nonuniform cell edges (length n + 1). Nearest-cell sampling; the colorbar uses the actual mapping. For category names see `viz.categorical_heatmap`, for very large grids `viz.large_heatmap`.

## Examples

### Basic examples

```python
fig = viz.heatmap([[1, 2], [3, 4]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

```python
fig = viz.heatmap([[1, 2], [3, None]], x=[0, 1, 4], y=[0, 2, 3])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
M = [[1, 2, 3], [4, 5, 6], [7, 8, 10]]
fig = viz.heatmap(M, colors='heat', color_range=(1, 20), norm='log')
p = fig.spec.to_dict()['plots'][0]
(p['color_scale']['colors'][0], p['color_scale']['domain'], p['color_scale']['norm'])
```
```text
= ('#180b30', [1, 20], 'log')
```

```python
M = [[1, 2, 3], [4, 5, 6], [7, 8, 10]]
fig = viz.heatmap(M, mode='contourf', levels=4, interpolation='linear')
p = fig.spec.to_dict()['plots'][0]
(p['mode'], p['levels'], p['interpolation'])
```
```text
= ('contourf', [2.8, 4.6, 6.4, 8.2], 'linear')
```

```python
M = [[1, 2, 3], [4, 5, 6], [7, 8, 10]]
fig = viz.heatmap(M, label='V', show_colorbar=False, resolution=16)
p = fig.spec.to_dict()['plots'][0]
(p['label'], p['show_colorbar'], p['resolution'])
```
```text
= ('V', False, 16)
```

```python
fig = viz.heatmap([[1, 2], [3, 4]], mode='contour', labels=True, mask=[[False, True], [False, False]])
p = fig.spec.to_dict()['plots'][0]
(p['contour_labels'], p['grid'])
```
```text
= (True, [[1.0, None], [3.0, 4.0]])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` | cell edges along x, or (lo, hi) for evenly spaced cells (default: 0 to the number of columns) |
| `y` |  | `None` | cell edges along y, or (lo, hi) for evenly spaced cells (default: 0 to the number of rows) |
| `mode` |  | `'density'` | "density" (default), "contour" or "contourf" |
| `colors` | str | `'viridis'` | a palette name ("viridis", "diverging", ...) or a list of colors |
| `color_range` | (lo, hi) | `None` | fixed color range for comparable panels (default: estimated from a 9 x 9 grid at creation) |
| `norm` | str | `'linear'` | "linear", "log", "symlog" or "cyclic" |
| `levels` | int \| list | `9` | a count of automatic levels or an explicit list (up to 32) |
| `resolution` | int | `64` | cells per axis (at most 128 for scalar grids) |
| `show_colorbar` | bool | `True` | draw the colorbar (at most two per leaf) |
| `label` |  | `'\\text{Values}'` | colorbar label (LaTeX allowed) |
| `interpolation` |  | `None` | "nearest" (cells; default for density) or "linear" (default for the contour modes) |
| `labels` | bool | `False` | label the isolines |
| `mask` | matrix of bool | `None` | True for cells to leave out (same shape as values) |

## Related functions

[`viz.matrix_plot`](viz.matrix_plot.md) · [`viz.density`](viz.density.md) · [`viz.large_heatmap`](viz.large_heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
