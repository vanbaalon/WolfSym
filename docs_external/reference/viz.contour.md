# viz.contour

> `viz.contour(f, x=(lo, hi), y=(lo, hi), levels=9)`  
> contour lines of f(x, y).

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments: `x=(lo, hi)`, `y=(lo, hi)` (a variable can be given as `(symbol, lo, hi)` when two symbols are ambiguous).
- Each grid cell is split around its centre and interpolated linearly on the triangle edges; masked, nonfinite and branch-cut cells are skipped and counted. `viz.contourf` fills between levels.
- Script: `contourPlot`.

## Examples

### Basic examples

```python
fig = viz.contour(x*x + y*y, x=(-3, 3), y=(-3, 3), levels=[1, 4])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'contour')]
```

### Options

```python
fig = viz.contour(x*y, x=(0.1, 1), y=(0.1, 1), colors='heat', color_range=(0.01, 1), norm='log', labels=True)
p = fig.spec.to_dict()['plots'][0]
(p['color_scale']['domain'], p['color_scale']['norm'], p['color_scale']['colors'][0], p['contour_labels'])
```
```text
= ([0.01, 1], 'log', '#180b30', True)
```

```python
fig = viz.contour(x*y, x=(0, 1), y=(0, 1), resolution=16, show_colorbar=False, mask=viz.gt(x, y))
p = fig.spec.to_dict()['plots'][0]
(p['resolution'], p['show_colorbar'], 'mask' in p)
```
```text
= (16, False, True)
```

```python
fig = viz.contour(a*x*y, x=(0, 1), y=(0, 1), parameters={a: viz.slider(0, 3, value=1)})
[i['name'] for i in fig.spec.to_dict()['inputs']]
```
```text
= ['x', 'a']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `levels` | int \| list | `9` | a count of automatic levels or an explicit list (up to 32) |
| `colors` | str | `'viridis'` | a palette name ("viridis", "diverging", ...) or a list of colors |
| `color_range` | (lo, hi) | `None` | fixed color range for comparable panels (default: estimated from a 9 x 9 grid at creation) |
| `norm` | str | `'linear'` | "linear", "log", "symlog" or "cyclic" |
| `resolution` | int | `64` | cells per axis (at most 128 for scalar grids) |
| `show_colorbar` | bool | `True` | draw the colorbar (at most two per leaf) |
| `mask` | Condition | `None` | a condition (`viz.gt(...)`, `&`, `\|`) excluding cells |
| `labels` | bool | `False` | label the isolines |
| `parameters` | dict | `None` | a mapping symbol -> slider or number |

## Related functions

[`contourPlot`](contourPlot.md) · [`viz.contourf`](viz.contourf.md) · [`viz.implicit`](viz.implicit.md) · [`viz.density`](viz.density.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
