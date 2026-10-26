# publishPlot

> `publishPlot(fig, directory)`  
> write a publication bundle; returns the path of its manifest.

*Module:* `wolfsymb.script`

## Details

- The bundle contains `figure.html`, `figure.json`, `figure.svg`, `index.html` and `manifest.json` (sources, hashes, sampling settings, fonts, raster layers). The SVG needs Node. Check a bundle offline with `viz.verify_publication(directory)`.
- `wolfsymb run --figures file.ws` publishes every figure of a script beside it, with an index.

## Examples

### Basic examples

The call writes a directory, so the example runs in a temporary one.


```python
import io, os, tempfile
from wolfsymb.script import run_text
d = tempfile.mkdtemp()
out = io.StringIO()
run_text(f'f := plot(sin(x), {{x, 0, 6}})\npublishPlot(f, "{d}/pub")\n', out=out)
sorted(os.listdir(d + '/pub'))
```
```text
= ['figure.html', 'figure.json', 'figure.svg', 'index.html', 'manifest.json']
```

### Scope

The same in a script; `tmp` holds the name of a temporary directory and `void` suppresses the echo of the manifest path.


```ws
f := plot(sin(x), {x, 0, 6})
void(publishPlot(f, stringJoin(tmp, "/pub")))
f
```
```text
Figure(wolfsymb.visual/1, 840×500, e96d6476b809)
```

## Related functions

[`savePlot`](savePlot.md) · [`viz.verify_publication`](viz.verify_publication.md) · [`viz.Figure`](viz.Figure.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
