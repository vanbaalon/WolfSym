# viz.rug

> `viz.rug(values, *, height=0.08, **options)`  
> Tick marks of the sample values along an axis.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.rug([1, 2, 2, 3])
len(fig.spec.to_dict()['scene'])
```
```text
= 4
```

### Options

```python
fig = viz.rug([1, 2], height=0.2)
fig.spec.to_dict()['yrange']
```
```text
= [-0.02, 0.30000000000000004]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `height` |  | `0.08` |  |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
