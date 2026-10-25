# viz.matrix_plot

> `viz.matrix_plot(values)`  
> a matrix as colored cells, first row on top.

*Module:* `wolfsymb.viz`

## Details

- Same options as `viz.heatmap`; `viz.sparsity` shows only the nonzero pattern.

## Examples

### Basic examples

```python
fig = viz.matrix_plot([[1, 0], [0, 1]])
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'density')]
```

## Related functions

[`viz.heatmap`](viz.heatmap.md) · [`viz.sparsity`](viz.sparsity.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
