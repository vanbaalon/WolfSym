# contourPlot

> `contourPlot(f, {x, a, b}, {y, c, d})`  
> contour lines of f(x, y) over the rectangle (nine levels).
>
> `contourPlot(f, {x, a, b}, {y, c, d}, "resolution" -> n, ...)`  
> with options as string rules.

*Module:* `wolfsymb.script`

## Details

- Same ranges and options as `densityPlot`. Levels, filled contours, labels and the implicit form `f = level` need the Python functions `viz.contour`, `viz.contourf` and `viz.implicit`.
- Contour extraction splits each grid cell and interpolates linearly; it cannot certify small components, tangencies or unsampled oscillations. Unresolved cells have an amber overlay.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `ContourPlot[f, {x, a, b}, {y, c, d}]`.

## Examples

### Basic examples

```ws
contourPlot(x^2 + y^2, {x, -3, 3}, {y, -3, 3})
```
```text
Figure(wolfsymb.visual/4, 840×540, a9c504727f4b)
```

```python
fig = viz.contour(x*x + y*y, x=(-3, 3), y=(-3, 3), levels=[1, 4])
d = fig.spec.to_dict()
[(p['kind'], p['mode'], p['levels']) for p in d['plots']]
```
```text
= [('field', 'contour', [1, 4])]
```

### Scope

```ws
contourPlot(sin(x) cos(y), {x, -3, 3}, {y, -3, 3}, "resolution" -> 48)
```
```text
Figure(wolfsymb.visual/4, 840×540, 25a640052ba6)
```

## Related functions

[`viz.contour`](viz.contour.md) · [`viz.contourf`](viz.contourf.md) · [`viz.implicit`](viz.implicit.md) · [`densityPlot`](densityPlot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
