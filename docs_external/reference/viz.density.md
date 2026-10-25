# viz.density

> `viz.density(f, x=(lo, hi), y=(lo, hi))`  
> a color map of f(x, y) with a colorbar.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments: `x=(lo, hi)`, `y=(lo, hi)` (a variable can be given as `(symbol, lo, hi)` when two symbols are ambiguous).
- Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.
- The grid is an explicit raster layer in exports; nonfinite cells are masked. Script: `densityPlot`.

## Examples

### Basic examples

```python
fig = viz.density(sin(x*y), x=(-3, 3), y=(-3, 3))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

```python
fig = viz.density(sin(x)*cos(y), x=(-3, 3), y=(-3, 3), mask=viz.gt(x*x + y*y, 1), colors='diverging', color_range=(-1, 1))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

### Options

```python
fig = viz.density(x*y, x=(0.1, 1), y=(0.1, 1), norm='log', levels=4, labels=True, resolution=16, show_colorbar=False)
p = fig.spec.to_dict()['plots'][0]
(p['color_scale']['norm'], p['levels'], p['contour_labels'], p['resolution'], p['show_colorbar'])
```
```text
= ('log', [0.20800000000000002, 0.406, 0.604, 0.802], True, 16, False)
```

```python
fig = viz.density(a*x*y, x=(0, 1), y=(0, 1), parameters={a: viz.slider(0, 3, value=1)})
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

[`densityPlot`](densityPlot.md) · [`viz.contour`](viz.contour.md) · [`viz.heatmap`](viz.heatmap.md) · [`viz.region`](viz.region.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
