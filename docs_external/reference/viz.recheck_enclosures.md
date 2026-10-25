# viz.recheck_enclosures

> `viz.recheck_enclosures(figure, *, prec=128)`  
> Re-evaluate the retained boxes of an `enclosure_plot` at a precision; returns statuses and containment.

*Module:* `wolfsymb.viz`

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

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
