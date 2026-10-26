# viz.mosaic

> `viz.mosaic(table, *, row_labels=None, column_labels=None, **options)`  
> Mosaic plot of a nonnegative contingency table (areas are proportional to the counts).

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

## Examples

### Basic examples

```python
fig = viz.mosaic([[3, 1], [2, 4]])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.mosaic([[1, 2], [3, 4]], row_labels=['r', 's'], column_labels=['c', 'd'])
d = fig.spec.to_dict()['data_context']
(d['row_labels'], d['column_labels'])
```
```text
= (['r', 's'], ['c', 'd'])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `row_labels` |  | `None` | labels of the rows, recorded in the figure metadata |
| `column_labels` |  | `None` | labels of the columns, recorded in the figure metadata |

## Related functions

[`viz.pie`](viz.pie.md) · [`viz.bar`](viz.bar.md) · [`viz.correlation`](viz.correlation.md) · [`viz.joint_plot`](viz.joint_plot.md) · [`viz.kde2d`](viz.kde2d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
