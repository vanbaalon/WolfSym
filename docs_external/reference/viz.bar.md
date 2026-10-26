# viz.bar

> `viz.bar(values, labels=None, mode="grouped", horizontal=False)`  
> a bar chart.

*Module:* `wolfsymb.viz`

## Details

- `values` is a list, or a list of series for several bars per category. Signed stacks use separate positive and negative baselines.

## Examples

### Basic examples

```python
fig = viz.bar([3, 5, 2], labels=['a', 'b', 'c'])
len(fig.spec.to_dict()['scene'])
```
```text
= 3
```

```python
fig = viz.bar([[3, 5, 2], [1, 2, 3]], labels=['a', 'b', 'c'], mode='stacked')
len(fig.spec.to_dict()['scene'])
```
```text
= 6
```

### Options

```python
fig = viz.bar([1, 2], horizontal=True)
fig.spec.to_dict()['data_context']['horizontal']
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | category labels, one per position (default "1", "2", ...); a dict input supplies them from its keys |
| `mode` |  | `'grouped'` | "grouped" (side by side, default), "stacked" or "normalized" (stacked, every category scaled to sum 1; nonnegative data) |
| `horizontal` |  | `False` | draw horizontal bars |

## Related functions

[`viz.pie`](viz.pie.md) · [`viz.histogram`](viz.histogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
