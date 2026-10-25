# viz.parallel

> `viz.parallel(rows, *, labels=None, ranges=None, **options)`  
> Parallel-coordinates plot of rows over axes with explicit ranges.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.parallel([[1, 2, 3], [2, 3, 1]])
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Options

```python
fig = viz.parallel([[1, 2, 3], [2, 3, 1]], labels=['p', 'q', 'r'], ranges=[(0, 5)] * 3)
d = fig.spec.to_dict()['data_context']
(d['labels'], d['ranges'])
```
```text
= (['p', 'q', 'r'], [[0, 5], [0, 5], [0, 5]])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` |  |
| `ranges` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
