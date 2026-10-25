# viz.pie

> `viz.pie(values, labels=None, donut=0)`  
> a pie chart (donut: inner radius fraction).

*Module:* `wolfsymb.viz`

## Details

- The angle definition is recorded in the specification. Values are nonnegative.

## Examples

### Basic examples

```python
fig = viz.pie([3, 5, 2], labels=['a', 'b', 'c'])
len(fig.spec.to_dict()['scene'])
```
```text
= 6
```

### Options

```python
fig = viz.pie([1, 2], donut=0.5)
fig.spec.to_dict()['data_context']['kind']
```
```text
= donut
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` |  |
| `donut` |  | `0` |  |

## Related functions

[`viz.bar`](viz.bar.md) · [`viz.mosaic`](viz.mosaic.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
