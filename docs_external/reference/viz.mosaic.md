# viz.mosaic

> `viz.mosaic(table, *, row_labels=None, column_labels=None, **options)`  
> Mosaic plot of a nonnegative contingency table (areas are proportional to the counts).

*Module:* `wolfsymb.viz`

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
| `row_labels` |  | `None` |  |
| `column_labels` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
