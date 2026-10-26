# viz.violin

> `viz.violin(groups, *, labels=None, bandwidth=None, **options)`  
> Violin plots: a Gaussian kernel density per group, with the kernel and bandwidth recorded.

*Module:* `wolfsymb.viz`

## Details

- Drawn as a scene of primitives derived from the supplied data; extra keyword options are figure options such as `title`, `xlabel`, `ylabel`, `width`, `height` and `theme`. Each primitive carries its source values as metadata (shown on hover).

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
| `labels` |  | `None` | category labels, one per position (default "1", "2", ...); a dict input supplies them from its keys |
| `bandwidth` |  | `None` | Gaussian kernel bandwidth (default: Silverman's rule 1.06 sigma n^(-1/5) with the effective sample size) |

## Related functions

[`viz.box`](viz.box.md) · [`viz.quantile`](viz.quantile.md) · [`viz.rug`](viz.rug.md) · [`viz.qq`](viz.qq.md) · [`viz.kde`](viz.kde.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
