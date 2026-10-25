# viz.ternary

> `viz.ternary(points, *, labels=('A', 'B', 'C'), joined=False, **options)`  
> Points in a ternary diagram (nonnegative triples normalized to sum 1).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.ternary([(1, 1, 1), (2, 1, 1)])
len(fig.spec.to_dict()['scene'])
```
```text
= 16
```

### Options

```python
fig = viz.ternary([(.2, .3, .5), (.4, .4, .2)], labels=('p', 'q', 'r'), joined=True)
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= line
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `labels` |  | `"('A', 'B', 'C')"` |  |
| `joined` |  | `False` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
