# densityPlot

> `densityPlot(f, {x, a, b}, {y, c, d})`  
> a color map of f(x, y) over the rectangle, with a colorbar.
>
> `densityPlot(f, {x, a, b}, {y, c, d}, "resolution" -> n, ...)`  
> with options as string rules.

*Module:* `wolfsymb.script`

## Details

- Options: `"resolution"` (16 to 256 cells per axis, default 64; a value outside is an error), `"title"`, `"xlabel"`, `"ylabel"`, `"width"`, `"height"`, `"theme"`, `"parameters"`, `"label"` (the colorbar label), `"component"`. Any other option, `"quality"` included, is a script error naming the accepted forms. Colors, levels and masks are not options in scripts: use `viz.density` from Python.
- The color range is estimated from a 9 x 9 grid at creation and then kept. Nonfinite cells are masked. The field is a raster layer in exports; axes and text stay vector.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `DensityPlot[f, {x, a, b}, {y, c, d}]`.

## Examples

### Basic examples

```ws
densityPlot(sin(x y), {x, -3, 3}, {y, -3, 3})
```
```text
Figure(wolfsymb.visual/4, 840×540, c19bf5a6d79a)
```

```python
fig = viz.density(sin(x*y), x=(-3, 3), y=(-3, 3))
d = fig.spec.to_dict()
(d['schema'], [(p['kind'], p['mode']) for p in d['plots']])
```
```text
= ('wolfsymb.visual/4', [('field', 'density')])
```

### Scope

```ws
densityPlot(x^2 - y^2, {x, -2, 2}, {y, -2, 2}, "resolution" -> 32, "label" -> "u")
```
```text
Figure(wolfsymb.visual/4, 840×540, 1f7746180a49)
```

## Related functions

[`viz.density`](viz.density.md) · [`contourPlot`](contourPlot.md) · [`plot3d`](plot3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
