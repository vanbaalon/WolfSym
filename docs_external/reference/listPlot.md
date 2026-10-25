# listPlot

> `listPlot({{x1, y1}, {x2, y2}, ...})`  
> scatter plot of the points.
>
> `listPlot({y1, y2, ...})`  
> the values against 1, 2, ....
>
> `listPlot(data, "mode" -> m, "color" -> c, "label" -> l, ...)`  
> mode and styling as string rules.

*Module:* `wolfsymb.script`

## Details

- `"mode"` is one of `"scatter"` (default), `"line"`, `"step"`, `"stem"`, `"area"`, `"lollipop"`...: see `viz.list_plot`. Other options: `"title"`, `"xlabel"`, `"ylabel"`, `"width"`, `"height"`, `"theme"`, `"color"` (a CSS color string), `"label"`. (`"quality"` is rejected: internal `TypeError`.)
- The data are exact numbers (integers, fractions) or float values from the script; rows have stable identities (`ids` in Python).
- `"xrange"` and `"yrange"` are listed as options but fail here (`Object of type Expr is not JSON serializable`): use `viz.list_plot(..., xrange=(lo, hi))` from Python.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `ListPlot` (points) and `ListLinePlot` (`"mode" -> "line"`).

## Examples

### Basic examples

```ws
listPlot({{1, 2}, {2, 5}, {3, 4}})
listPlot({3, 1, 2})
```
```text
Figure(wolfsymb.visual/4, 840×540, bab02cf255f4)
Figure(wolfsymb.visual/4, 840×540, a2ba8845b578)
```

```python
fig = viz.list_plot([(1, 2), (2, 5), (3, 4)])
d = fig.spec.to_dict()
[(p['kind'], p['mode'], len(p['data'])) for p in d['plots']]
```
```text
= [('series', 'scatter', 3)]
```

### Scope

```ws
listPlot({{1, 2}, {2, 5}, {3, 4}}, "mode" -> "line", "title" -> "trend")
listPlot({{1, 2}, {2, 5}}, "color" -> "#b94d31", "label" -> "d")
```
```text
Figure(wolfsymb.visual/4, 840×540, 590b8b16ad91)
Figure(wolfsymb.visual/4, 840×540, 9e2f2413bebf)
```

## Related functions

[`viz.list_plot`](viz.list_plot.md) · [`viz.list_line`](viz.list_line.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
