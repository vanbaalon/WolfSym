# enclosurePlot

> `enclosurePlot(f, {x, a, b})`  
> certified real enclosures of f on 32 fixed boxes of [a, b].
>
> `enclosurePlot(f, {x, a, b}, "cells" -> n, "prec" -> p)`  
> the number of boxes and the working precision in bits.

*Module:* `wolfsymb.script`

## Details

- Reuses the core's interval evaluation (`evaluate_box`): each box keeps its exact input and outward float64 bounds. Only finite, certified, real enclosures are drawn; unknown, unsupported or unresolved boxes remain explicit records (never invented bounds). A `dependency` flag warns that repeated inputs may widen the natural interval extension. The statement concerns values on the boxes, not topology.
- Options: `"cells"` (default 32), `"prec"` (bits, default 80), `"title"`, `"width"`, `"height"`, `"theme"`.
- The value is a `Figure`; the echo is `Figure(<schema>, <width>x<height>, <hash>)` (the hash identifies the specification). It is stored in the script's figure list (at most 64 per script, used by `wolfsymb run --figures` and `--md`).
- Python: `enclosure_plot(f, (x, a, b))`; `viz.recheck_enclosures(fig, prec=128)` re-evaluates the boxes.

## Examples

### Basic examples

```ws
enclosurePlot(sin(x), {x, 0, 6}, "cells" -> 16)
```
```text
Figure(wolfsymb.visual/2, 840×500, 428a68eadee9)
```

### Scope

```ws
enclosurePlot(x^2 - 2, {x, 0, 2}, "cells" -> 8, "prec" -> 64)
```
```text
Figure(wolfsymb.visual/2, 840×500, 09dc902eef04)
```

## Related functions

[`enclosure_plot`](enclosure_plot.md) · [`samplePlot`](samplePlot.md) · [`plot`](plot.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
