# viz.dendrogram

> `viz.dendrogram(linkage, *, labels=None, **options)`  
> Dendrogram of ascending linkage rows (a, b, distance, size).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.dendrogram([(0, 1, 1.0, 2), (2, 3, 2.0, 3)])
len(fig.spec.to_dict()['scene'])
```
```text
= 2
```

### Options

```python
fig = viz.dendrogram([[0, 1, 1.0, 2]], labels=['p', 'q'])
fig.spec.to_dict()['data_context']['labels']
```
```text
= ['p', 'q']
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `None` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
