# gridPlot

> `gridPlot({fig1, fig2, ...})`  
> a grid of figures, two columns by default.
>
> `gridPlot({{fig1, fig2}, {fig3, fig4}})`  
> explicit rows.
>
> `gridPlot(figures, "title" -> t, "width" -> w, ...)`  
> options as string rules.

*Module:* `wolfsymb.script`

## Details

- Takes a flat list or a list of rows of figures; the options that apply are `"title"`, `"width"`, `"height"`, `"theme"`. `columns`, `sharex`, `sharey`, `names`, `legend` and `colorbars` of `viz.grid` are not available as script options.
- Compatible parameter controls are shared across the panels; the result is a `wolfsymb.visual/3` document (v1 to v4 leaves keep their own cameras). At most 16 panels. The figures are not changed.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `GraphicsGrid[{{g1, g2}, {g3, g4}}]`.

## Examples

### Basic examples

```ws
a := plot(sin(x), {x, 0, 6})
b := plot(cos(x), {x, 0, 6})
gridPlot({{a, b}})
```
```text
Figure(wolfsymb.visual/3, 1200×442, ab3d3b62dfdd)
```

### Scope

```ws
a := plot(sin(k x), {x, 0, 6}, "parameters" -> {k -> slider(1, 3, 1)})
b := plot(cos(k x), {x, 0, 6}, "parameters" -> {k -> slider(1, 3, 1)})
gridPlot({a, b}, "title" -> "one slider", "width" -> 900)
```
```text
Figure(wolfsymb.visual/3, 900×474, ab4c7b77e951)
```

## Related functions

[`viz.grid`](viz.grid.md) · [`overlayPlot`](overlayPlot.md) · [`viz.inset`](viz.inset.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
