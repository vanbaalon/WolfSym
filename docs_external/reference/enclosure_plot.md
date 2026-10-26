# enclosure_plot

> `enclosure_plot(f, (x, a, b), cells=32, prec=80)`  
> certified real enclosures on fixed boxes.
>
> `enclosure_plot(f, (x, a, b), time_limit=s, cancel=callable)`  
> bounded in time, cancellable.

*Module:* `wolfsymb`

## Details

- Uses `evaluate_box`; only finite, certified, real boxes are drawn. Unknown, unsupported and unresolved boxes stay as explicit records; a certified complex box is kept by status but not drawn. The bounds concern function values on the boxes, not topology. `viz.recheck_enclosures(fig, prec=128)` re-evaluates the retained boxes and reports statuses and containment.

## Examples

### Basic examples

```python
fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)
d = fig.spec.to_dict()
(d['schema'], len(d['scene']))
```
```text
= ('wolfsymb.visual/2', 8)
```

### Options

```python
fig = enclosure_plot(sin(x), (x, 0, 6), cells=8, time_limit=60, cancel=lambda: False)
len(fig.spec.to_dict()['scene'])
```
```text
= 8
```

### Properties and relations

```python
fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)
r = viz.recheck_enclosures(fig, prec=128)
(type(r).__name__, len(r))
```
```text
= ('list', 8)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `cells` |  | `32` | number of boxes into which the range is cut, an integer from 2 to 128 |
| `prec` |  | `80` | working precision in bits |
| `time_limit` |  | `None` | seconds before the evaluation stops with `TimeBudgetExceeded` (None: no limit) |
| `cancel` |  | `None` | a callable checked between bounded chunks; when it returns True the computation stops and the figure keeps the finished part (it is never saved) |

## Related functions

[`enclosurePlot`](enclosurePlot.md) · [`sample_plot`](sample_plot.md) · [`viz.recheck_enclosures`](viz.recheck_enclosures.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
