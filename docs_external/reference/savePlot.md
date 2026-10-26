# savePlot

> `savePlot(fig, path)`  
> write the figure to a file; returns the path.

*Module:* `wolfsymb.script`

## Details

- The format follows the extension: `.html` a self-contained interactive page (about 1.7 MB: the renderer and math glyphs are embedded), `.json` the canonical specification, `.svg` a vector image (needs Node), `.pdf` and `.png` the optional CairoSVG export (`pip install 'wolfsymb[viz-export]'`; an adjacent `.manifest.json` is written).
- The first argument must be a figure and the second a string. Relative paths are relative to the current directory.
- Mathematica: `Export[path, fig]` (not aliased).

## Examples

### Basic examples

The call writes a file, so the example runs in a temporary directory.


```python
import io, os, tempfile
from wolfsymb.script import run_text
d = tempfile.mkdtemp()
out = io.StringIO()
run_text(f'f := plot(sin(x), {{x, 0, 6}})\nsavePlot(f, "{d}/sine.json")\n', out=out)
sorted(os.listdir(d))
```
```text
= ['sine.json']
```

### Scope

In a script, `savePlot(f, "sine.html")` writes the interactive page into the current directory. Here `tmp` holds the name of a temporary directory; `void` suppresses the echo of the path.


```ws
f := plot(sin(x), {x, 0, 6}, "title" -> "sine")
void(savePlot(f, stringJoin(tmp, "/sine.html")))
void(savePlot(f, stringJoin(tmp, "/sine.json")))
f
```
```text
Figure(wolfsymb.visual/1, 840×500, 53a39fec7300)
```

## Related functions

[`publishPlot`](publishPlot.md) · [`plot`](plot.md) · [`viz.Figure`](viz.Figure.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
