# samplePlot

> `samplePlot(f, {x, a, b})`  
> sample f with the core evaluator (257 points, Arb) into an offline plot.
>
> `samplePlot(f, {x, a, b}, "samples" -> n, "digits" -> d, "backend" -> b, "component" -> c)`  
> choose the number of points, the digits, the backend and the component.

*Module:* `wolfsymb.script`

## Details

- For functions the browser cannot evaluate (special functions: `besselJ`, `gamma`, polylogarithms...). Each point keeps its status, radius, midpoint and whether it is certified; unsupported or nonfinite samples remain gaps. The expression, variable, context and hashes accompany the records.
- `"backend" -> "arb"` (default) records certified point balls; `"compiled"` uses the native C code generator and records float64 estimates with `certified = False`, and raises when a head has no code (`besselJ`). `"component"` is `"re"` (default) or `"im"`; `"digits"` is the working precision (default 30); `"samples"` the number of points.
- These are point samples: nothing is claimed between points or beyond the interval. For enclosures use `enclosurePlot`.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Python: `sample_plot(f, (x, a, b))`.

## Examples

### Basic examples

```ws
samplePlot(besselJ(0, x), {x, 0, 20}, "samples" -> 65)
```
```text
Figure(wolfsymb.visual/4, 840×540, 3b0847b68c09)
```

### Scope

```ws
samplePlot(gamma(x), {x, 1/2, 4}, "samples" -> 33, "digits" -> 20)
```
```text
Figure(wolfsymb.visual/4, 840×540, 0c6c4ee46672)
```

## Related functions

[`sample_plot`](sample_plot.md) · [`enclosurePlot`](enclosurePlot.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
