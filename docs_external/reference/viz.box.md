# viz.box

> `viz.box(groups, labels=None)`  
> box-and-whisker plots of one or several samples.

*Module:* `wolfsymb.viz`

## Details

- Quartiles use (n - 1) p interpolation; points beyond the whiskers are drawn as outliers.

## Examples

### Basic examples

```python
fig = viz.box([[1, 2, 3, 4, 9], [2, 3, 4, 5, 6]])
len(fig.spec.to_dict()['scene'])
```
```text
= 13
```

### Options

```python
fig = viz.box([[1, 2, 3, 4], [2, 3, 4, 9]], labels=['p', 'q'], color='#ff0000')
[s['group'] for s in fig.spec.to_dict()['data_context']['summaries']]
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` | category labels, one per position (default "1", "2", ...); a dict input supplies them from its keys |
| `color` |  | `'#3067c9'` | stroke color of the boxes, whiskers and medians |

## Related functions

[`viz.violin`](viz.violin.md) · [`viz.histogram`](viz.histogram.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
