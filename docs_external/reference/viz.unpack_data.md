# viz.unpack_data

> `viz.unpack_data(figure, plot=0)`  
> The original rows of a packed figure, never the display aggregation.

*Module:* `wolfsymb.viz`

## Details

- Recover original binary rows, never the display aggregation.

## Examples

### Basic examples

```python
viz.unpack_data(viz.large_list_plot([(0, 0), (1, 1)]))
```
```text
= [[0.0, 0.0], [1.0, 1.0]]
```

### Options

```python
lp = viz.large_list_plot([(0, 0), (1, 1)])
lq = viz.large_list_plot([(0, 5), (1, 7)])
viz.unpack_data(viz.overlay(lp, lq), plot=1)
```
```text
= [[0.0, 5.0], [1.0, 7.0]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `plot` |  | `0` | index of the packed plot in the figure |

## Related functions

[`viz.large_heatmap`](viz.large_heatmap.md) · [`viz.verify_publication`](viz.verify_publication.md) · [`viz.large_list_plot`](viz.large_list_plot.md) · [`viz.with_numeric_backend`](viz.with_numeric_backend.md) · [`viz.VisualSpec`](viz.VisualSpec.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
