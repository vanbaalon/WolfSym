# viz.rug

> `viz.rug(values, *, height=0.08, **options)`  
> Tick marks of the sample values along an axis.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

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
| `height` |  | `0.08` | length of the rug ticks in y units |

## Related functions

[`viz.kde`](viz.kde.md) · [`viz.box`](viz.box.md) · [`viz.survival`](viz.survival.md) · [`viz.violin`](viz.violin.md) · [`viz.ecdf`](viz.ecdf.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
