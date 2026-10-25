# viz.list_contour

> `viz.list_contour(values)`  
> contour lines of a scalar grid, bilinear interpolation.

*Module:* `wolfsymb.viz`

## Details

- Optional nonuniform node coordinates; `viz.list_contourf` fills between levels.

## Examples

### Basic examples

```python
fig = viz.list_contour([[0, 1, 2], [1, 2, 3], [2, 3, 4]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'contour')]
```

## Related functions

[`viz.contour`](viz.contour.md) · [`viz.heatmap`](viz.heatmap.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
