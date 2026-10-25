# plot3d

> `plot3d(f, {x, a, b}, {y, c, d})`  
> the surface z = f(x, y) over the rectangle.
>
> `plot3d(f, {x, a, b}, {y, c, d}, "resolution" -> n, ...)`  
> with options as string rules.

*Module:* `wolfsymb.script`

## Details

- Both ranges are required; a range is `{x, a, b}` (also `list(x, a, b)`); a native range such as `{x, 0, 2 pi}` takes exact bounds (`pi`, fractions), converted to float64. The variable is bound for the expression only: an existing value of `x` in the script is not used and not changed.
- Options: `"resolution"` (grid points per axis, default 32), `"title"`, `"xlabel"`, `"ylabel"`, `"width"`, `"height"`, `"theme"`, `"parameters"`, `"label"`, `"quality"`.
- The surface is sampled locally; cells where the expression is not finite or crosses a guard (a pole, a branch) stay gaps. The viewer orbits, pans and zooms, offers perspective and orthographic cameras, and exports vector SVG (projected geometry) or a raster of the current GPU view.
- The ordinary function form is required for two variables: the binder `plot3d[x : a .. b](f)` takes one.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `Plot3D[f, {x, a, b}, {y, c, d}]`; `PlotPoints` is `"resolution"`.

## Examples

### Basic examples

```ws
plot3d(sin(x) cos(y), {x, -3, 3}, {y, -3, 3})
```
```text
Figure(wolfsymb.visual/5, 840×600, ec9cfcddf1ae)
```

```python
fig = viz.surface(sin(x)*cos(y), x=(-3, 3), y=(-3, 3))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['surface']
```

### Scope

```ws
plot3d(sin(x y), {x, -2, 2}, {y, -2, 2}, "resolution" -> 24, "title" -> "ripple")
plot3d(sqrt(1 - x^2 - y^2), {x, -1, 1}, {y, -1, 1})
```
```text
Figure(wolfsymb.visual/5, 840×600, 0f89f0f2e435)
Figure(wolfsymb.visual/5, 840×600, 560ca2f3f251)
```

## Related functions

[`viz.surface`](viz.surface.md) · [`densityPlot`](densityPlot.md) · [`contourPlot`](contourPlot.md) · [`viz.parametric_surface`](viz.parametric_surface.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
