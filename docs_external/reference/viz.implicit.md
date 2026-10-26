# viz.implicit

> `viz.implicit(f, level=0, x=(lo, hi), y=(lo, hi))`  
> the sampled curve f(x, y) = level.

*Module:* `wolfsymb.viz`

## Details

- The ranges are keyword arguments: `x=(lo, hi)`, `y=(lo, hi)` (a variable can be given as `(symbol, lo, hi)` when two symbols are ambiguous).
- No root isolation or topology guarantee: tangencies and small components can be missed; unresolved cells carry an amber overlay.
- Mathematica: `ContourPlot[f == level, ...]`.

## Examples

### Basic examples

```python
fig = viz.implicit(x*x + y*y - 1, x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'implicit')]
```

```python
fig = viz.implicit(x*x + y*y, level=2, x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'implicit')]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `level` |  | `0` | the curve drawn is f(x, y) = level |

## Related functions

[`viz.contour`](viz.contour.md) · [`viz.region`](viz.region.md) · [`viz.implicit_plot3d`](viz.implicit_plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
