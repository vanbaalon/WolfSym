# viz.complex_list

> `viz.complex_list(values, *, joined=False, **options)`  
> Supplied complex numbers as points in the plane (`joined=True` connects them).

*Module:* `wolfsymb.viz`

## Details

- Built on `viz.list_plot`: extra keyword options set the series style (`color`, `label`, `ids`, `marker_size`, ...) and the figure (`title`, `xlabel`, `ylabel`, `width`, `height`, `theme`, scales and ticks).

## Examples

### Basic examples

```python
fig = viz.complex_list([1 + 2j, 2 - 1j])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('series', 'scatter')]
```

### Options

```python
fig = viz.complex_list([1 + 1j, 2], joined=True)
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= line
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `joined` |  | `False` | join the points by a line in input order (False: markers only) |

## Related functions

[`viz.complex_heatmap`](viz.complex_heatmap.md) · [`viz.complex_parametric`](viz.complex_parametric.md) · [`viz.complex_grid`](viz.complex_grid.md) · [`viz.re_im`](viz.re_im.md) · [`viz.complex_contour`](viz.complex_contour.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
