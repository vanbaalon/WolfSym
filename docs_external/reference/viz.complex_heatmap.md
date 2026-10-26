# viz.complex_heatmap

> `viz.complex_heatmap(values, *, x=None, y=None, component='abs', domain_coloring=True, **options)`  
> Domain coloring of a supplied grid of complex numbers.

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.heatmap`: extra keyword options such as `norm`, `levels`, `show_colorbar`, `label`, `mask` and the figure options (`title`, `width`, `height`, `theme`, ...) apply.

## Examples

### Basic examples

```python
fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'domain-color')]
```

### Options

```python
fig = viz.complex_heatmap([[1 + 1j, 2], [3, 4j]], x=[0, 1, 2], y=[0, 1, 2], component='arg', domain_coloring=False)
p = fig.spec.to_dict()['plots'][0]
(p['component'], p['grid_domain'])
```
```text
= ('arg', [0, 2, 0, 2])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` | cell edges along x, or (lo, hi) for evenly spaced cells |
| `y` |  | `None` | cell edges along y, or (lo, hi) for evenly spaced cells |
| `component` |  | `'abs'` | scalar shown when domain_coloring=False: "abs" (default), "re", "im", "arg" or "logabs" |
| `domain_coloring` |  | `True` | color by the phase with a cyclic palette (True, default); False: a scalar color map of `component` |

## Related functions

[`viz.complex_grid`](viz.complex_grid.md) · [`viz.complex_list`](viz.complex_list.md) · [`viz.complex_contour`](viz.complex_contour.md) · [`viz.complex_parametric`](viz.complex_parametric.md) · [`viz.complex_density`](viz.complex_density.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
