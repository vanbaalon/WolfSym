# viz.chord

> `viz.chord(matrix, *, labels=None, **options)`  
> Chord diagram of a symmetric nonnegative matrix.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.chord([[0, 1], [1, 0]])
len(fig.spec.to_dict()['scene'])
```
```text
= 5
```

### Options

```python
fig = viz.chord([[0, 1], [1, 0]], labels=['p', 'q'])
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
