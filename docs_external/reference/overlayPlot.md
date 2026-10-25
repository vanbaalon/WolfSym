# overlayPlot

> `overlayPlot({fig1, fig2, ...})`  
> one figure with the curves of all in a single coordinate system.
>
> `overlayPlot(figures, "title" -> t, ...)`  
> options as string rules.

*Module:* `wolfsymb.script`

## Details

- Takes leaf figures (`plot`, `listPlot`, ...); the independent variables are matched by position, the domains are united. At most eight curves. Sources, hashes and contexts are retained (`overlay_sources`). Add annotations to a leaf before overlaying.
- Options: `"title"` and the other string rules `viz.overlay` accepts. `variable -> identity` and `shared_parameters` are not script options.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `Show[g1, g2]` (not aliased: `Show` is a general function).

## Examples

### Basic examples

```ws
a := plot(sin(x), {x, 0, 6})
b := plot(cos(x), {x, 0, 6})
overlayPlot({a, b})
```
```text
Figure(wolfsymb.visual/2, 840×500, e915bce289dc)
```

## Related functions

[`viz.overlay`](viz.overlay.md) · [`gridPlot`](gridPlot.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
