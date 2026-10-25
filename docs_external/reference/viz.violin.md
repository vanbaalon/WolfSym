# viz.violin

> `viz.violin(groups, *, labels=None, bandwidth=None, **options)`  
> Violin plots: a Gaussian kernel density per group, with the kernel and bandwidth recorded.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.violin([[1, 2, 3, 4, 5], [2, 3, 4]])
len(fig.spec.to_dict()['scene'])
```
```text
= 2
```

### Options

```python
fig = viz.violin([[1, 2, 3, 4], [2, 3, 4, 9]], bandwidth=0.5, labels=['p', 'q'])
fig.spec.to_dict()['data_context']['groups'][0]['bandwidth']
```
```text
= 0.5
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` |  |
| `bandwidth` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
