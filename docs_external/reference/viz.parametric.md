# viz.parametric

> `viz.parametric([fx, fy], t=(t, lo, hi))`  
> the plane curve (fx(t), fy(t)).
>
> `viz.parametric(..., orientation=True, color_by=expr, resolution=n)`  
> arrows, coloring by an expression, 16 to 256 samples.

*Module:* `wolfsymb.viz`

## Details

- Closed and self-intersecting curves need no special handling. `color_by` colors by a scalar expression of `t` and shares a colorbar. Expressions are native WolfSymb expressions, not Python callables; use exact constants (`rational(15, 100)*y`, not `.15*y`). Unsupported heads fail at construction.
- Script: `parametricPlot`.

## Examples

### Basic examples

```python
fig = viz.parametric([cos(t), sin(t)], t=(t, 0, 2*pi))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'curve')]
```

```python
fig = viz.parametric([sin(2*t), sin(3*t)], t=(t, 0, 2*pi), resolution=128, orientation=True)
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'curve')]
```

## Related functions

[`parametricPlot`](parametricPlot.md) · [`viz.polar`](viz.polar.md) · [`viz.parametric3d`](viz.parametric3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
