# viz.recheck_enclosures

> `viz.recheck_enclosures(figure, *, prec=128)`  
> Re-evaluate the retained boxes of an `enclosure_plot` at a precision; returns statuses and containment.

*Module:* `wolfsymb.viz`

## Details

- Re-evaluate retained boxes; return statuses and containment of new bounds.

## Examples

### Options

```python
fig = enclosure_plot(sin(x), (x, 0, 6), cells=8)
viz.recheck_enclosures(fig, prec=64)[0]
```
```text
= {'status': 'certified', 'contained': True}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `prec` |  | `128` | working precision in bits |

## Related functions

[`viz.stacked_curves`](viz.stacked_curves.md) · [`viz.fill_between`](viz.fill_between.md) · [`viz.polar`](viz.polar.md) · [`viz.parametric`](viz.parametric.md) · [`enclosure_plot`](enclosure_plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
