# viz.Figure

> `viz.Figure(spec)`  
> an immutable figure: a VisualSpec plus methods to view, save and compose it.
>
> `fig.save(path)`  
> write .html, .json, .svg (Node), .pdf or .png (CairoSVG).
>
> `fig.show()`  
> open a temporary offline HTML page in the default browser.
>
> `fig.publish(directory, width_mm=None)`  
> write a publication bundle (HTML, JSON, SVG, manifest).
>
> `fig.to_html() | fig.to_json() | fig.to_svg()`  
> the page, the canonical specification, the vector image as text.
>
> `viz.Figure.from_json(text)`  
> the figure of a saved specification.
>
> `fig.spec.to_dict()`  
> a copy of the specification as a dictionary (schema, domain, inputs, layers/plots/scene/three, provenance).
>
> `fig.diagnostics()`  
> samples, exclusions, unresolved intervals, warnings, rasterized layers, label layout.
>
> `fig.with_primitives(*primitives)`  
> a new figure with annotations added; the original is unchanged.
>
> `fig.interact(locators=(), probes=(), selection_group=None, animation=None)`  
> a new figure with portable interaction declarations.

*Module:* `wolfsymb.viz`

## Details

- Figures are immutable values; saving needs no kernel. `.html` (about 1.7 MB) embeds the renderer, the data and math glyphs and works offline; `.svg` keeps curves and math as vector paths and records a source manifest in its metadata; `.pdf`/`.png` need the optional `wolfsymb[viz-export]` extra and write a companion `.manifest.json`.
- In a notebook a figure displays through the MIME bundle `application/vnd.wolfsymb.visual+json` (with an HTML and a plain-text fallback). The echo `Figure(schema, WxH, hash)` is the same in scripts.
- Specifications are bounded: 1 MB, 512 scene nodes, 16 panels per document, 32 scientific layers per leaf.

## Examples

### Basic examples

```python
fig = viz.plot(sin(x), x=(0, 6))
fig
```
```text
= Figure(wolfsymb.visual/1, 840×500, e96d6476b809)
```

```python
d = fig.spec.to_dict()
(d['schema'], d['domain'], len(d['layers']))
```
```text
= ('wolfsymb.visual/1', [0.0, 6.0], 1)
```

```python
fig.diagnostics()['layers'][0]['warnings']
```
```text
= ['Heuristic float64 samples; no enclosure or global completeness guarantee.']
```

### Scope

```python
g = viz.Figure.from_json(fig.to_json())
g.spec.to_json() == fig.spec.to_json()
```
```text
= True
```

```python
marked = fig.with_primitives(viz.point((0, 0), name='zero'))
[s['kind'] for s in marked.spec.to_dict()['scene']], fig.spec.to_dict()['layers'] == marked.spec.to_dict()['layers']
```
```text
= (['point'], True)
```

```python
sorted(fig.mimebundle())
```
```text
= ['application/vnd.wolfsymb.visual+json', 'text/html', 'text/plain']
```

```python
import os, tempfile
d = tempfile.mkdtemp()
fig.save(d + '/f.json')
os.listdir(d)
```
```text
= ['f.json']
```

### Properties and relations

The schema depends on the kind of figure: v1 curves, v2 scenes, v3 documents (grid, inset), v4 scientific leaves, v5 3D.


```python
[viz.plot(sin(x), x=(0, 1)).spec.to_dict()['schema'], viz.graphics([viz.point((0, 0))]).spec.to_dict()['schema'],
 viz.grid([fig, fig]).spec.to_dict()['schema'], viz.histogram([1, 2]).spec.to_dict()['schema'],
 viz.surface(x*x, x=(0, 1), y=(0, 1)).spec.to_dict()['schema']]
```
```text
= ['wolfsymb.visual/1', 'wolfsymb.visual/2', 'wolfsymb.visual/3', 'wolfsymb.visual/4', 'wolfsymb.visual/5']
```

## Related functions

[`plot`](plot.md) · [`viz.grid`](viz.grid.md) · [`viz.graphics`](viz.graphics.md) · [`viz.VisualSpec`](viz.VisualSpec.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
