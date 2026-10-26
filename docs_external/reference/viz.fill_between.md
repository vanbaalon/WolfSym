# viz.fill_between

> `viz.fill_between(upper, lower=0, x=(lo, hi))`  
> the ribbon between two expressions.

*Module:* `wolfsymb.viz`

## Details

- Both boundary programs are retained, so the ribbon follows zoom and parameter changes. For stacked analytic ribbons use `viz.stacked_curves`, for supplied series `viz.stacked_area`.

## Examples

### Basic examples

```python
fig = viz.fill_between(sin(x), 0, x=(-3, 3))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'fill-between')]
```

### Options

```python
fig = viz.fill_between(a*x, lower=0, variable=x, x=(0, 1), parameters={a: viz.slider(0, 2, value=1)}, color='#ff0000', fill='#00ff00', yrange=(-1, 3))
d = fig.spec.to_dict()
(d['plots'][0]['color'], d['plots'][0]['fill'], d['yrange'], [i['name'] for i in d['inputs']])
```
```text
= ('#ff0000', '#00ff00', [-1, 3], ['x', 'a'])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `lower` |  | `0` | the lower boundary: an expression or a number (default 0) |
| `variable` |  | `None` | the variable the operation acts in |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions |
| `color` |  | `'#3067c9'` | color of the two boundary curves |
| `fill` |  | `'#b8cdf0'` | fill color of the ribbon |
| `yrange` |  | `None` | (lo, hi) of the y axis (default: from 129 samples of both boundaries) |

## Related functions

[`viz.stacked_curves`](viz.stacked_curves.md) · [`viz.band`](viz.band.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
