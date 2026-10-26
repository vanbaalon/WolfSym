# parametricPlot

> `parametricPlot({fx, fy}, {t, a, b})`  
> the plane curve (fx(t), fy(t)).
>
> `parametricPlot({fx, fy}, {t, a, b}, "resolution" -> n, ...)`  
> with options as string rules.

*Module:* `wolfsymb.script`

## Details

- A range is `{x, a, b}` (also `list(x, a, b)`); a native range such as `{x, 0, 2 pi}` takes exact bounds (`pi`, fractions), converted to float64. The variable is bound for the expression only: an existing value of `x` in the script is not used and not changed.
- The expressions form a list of two; a curve is closed or self-intersecting without special handling. `"resolution"` is 16 to 256 (default 64) and the other options are `"title"`, `"xlabel"`, `"ylabel"`, `"width"`, `"height"`, `"theme"`, `"parameters"`, `"label"`, `"color"`. Other options (`"samples"`, `"quality"`, ...) are a script error ("parametricPlot does not take the option ...").
- Orientation arrows and coloring by a second expression (`orientation`, `color_by`) are Python options of `viz.parametric`.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Mathematica: `ParametricPlot[{fx, fy}, {t, a, b}]`.

## Examples

### Basic examples

```ws
parametricPlot({cos(t), sin(t)}, {t, 0, 2 pi})
```
```text
Figure(wolfsymb.visual/4, 840×540, 13375e25e613)
```

```python
fig = viz.parametric([cos(t), sin(t)], t=(t, 0, 2*pi))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('parametric', 'curve')]
```

### Scope

```ws
parametricPlot({sin(2 t), sin(3 t)}, {t, 0, 2 pi}, "resolution" -> 128, "title" -> "Lissajous")
```
```text
Figure(wolfsymb.visual/4, 840×540, b7cbf5688ddb)
```

## Related functions

[`viz.parametric`](viz.parametric.md) · [`viz.polar`](viz.polar.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
