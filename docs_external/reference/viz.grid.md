# viz.grid

> `viz.grid(figures, columns=None, sharex=False, sharey=False, names=None, ...)`  
> a document of figures in a grid.

*Module:* `wolfsymb.viz`

## Details

- `figures` is a flat list or rectangular rows (`None` is an empty cell). `sharex`/`sharey` accept `True`, `False`, `'row'`, `'column'`. Compatible parameters share one control (by symbol identity); `legend` is `'shared'`, `'panel'` or `'none'`; `colorbars` takes up to four `viz.colorbar` declarations. At most 16 panels of at least 240 x 200. Script: `gridPlot`.

## Examples

### Basic examples

```python
a = viz.plot(sin(x), x=(0, 6))
b = viz.plot(cos(x), x=(0, 6))
fig = viz.grid([a, b], sharex=True)
d = fig.spec.to_dict()
(d['schema'], len(d['panels']), d['links'])
```
```text
= ('wolfsymb.visual/3', 2, {'x': [['panel:0', 'panel:1']], 'y': []})
```

### Options

```python
f1 = viz.plot(sin(x), x=(0, 6))
f2 = viz.plot(cos(x), x=(0, 6))
fig = viz.grid([f1, f2], columns=2, sharey=True, names=['A', 'B'], width=800, height=300, gap=8)
d = fig.spec.to_dict()
([(p['name'], p['rect']) for p in d['panels']], d['links'])
```
```text
= ([('A', [16, 16, 380, 218]), ('B', [404, 16, 380, 218])], {'x': [], 'y': [['panel:0', 'panel:1']]})
```

```python
f1 = viz.plot(sin(x), x=(0, 6))
f2 = viz.plot(cos(x), x=(0, 6))
fig = viz.grid([f1, f2], legend='none', title='pair', theme='dark')
d = fig.spec.to_dict()
(d['legend'], d['title'], d['theme'])
```
```text
= ('none', 'pair', 'dark')
```

```python
a = symbols('a')[0]
f1 = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
f2 = viz.plot(a*cos(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
[len(viz.grid([f1, f2], shared_parameters=s).spec.to_dict()['bindings']) for s in (True, False)]
```
```text
= [1, 2]
```

```python
h1 = viz.heatmap([[1, 2], [3, 4]], show_colorbar=False)
h2 = viz.heatmap([[2, 3], [4, 9]], show_colorbar=False)
bar = viz.colorbar(0, 10, label='v', panels=['panel:0', 'panel:1'])
fig = viz.grid([h1, h2], colorbars=[bar])
fig.spec.to_dict()['colorbars']
```
```text
= [{'colors': ['#3067c9', '#f7f9fc', '#b94d31'], 'domain': [0, 10], 'label': 'v', 'panels': ['panel:0', 'panel:1']}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `columns` |  | `None` | number of columns of a flat list (default min(2, n), at most 16); omit it for a nested list of rows |
| `sharex` |  | `False` | share the x axis between panels: False, True, "row" or "column" |
| `sharey` |  | `False` | share the y axis between panels: False, True, "row" or "column" |
| `shared_parameters` |  | `True` | controls with the same parameter identity and settings drive all panels together |
| `legend` |  | `'shared'` | "shared" (one legend under the document), "panel" (legends inside the panels) or "none" |
| `colorbars` |  | `'()'` | additional `viz.colorbar(...)` values drawn under the document |
| `names` |  | `None` | one display name per nonempty cell |
| `width` |  | `1200` | width of the whole document in pixels (240 to 4800) |
| `height` |  | `None` | height of the whole document in pixels (default: from the number of rows) |
| `gap` |  | `16` | gap between cells in pixels (0 to 100) |
| `title` |  | `''` | figure title (LaTeX allowed; empty: no title) |
| `theme` |  | `None` | document theme: "paper", "explore", "talk" or "dark" (default: the theme of the first panel) |

## Related functions

[`gridPlot`](gridPlot.md) · [`viz.overlay`](viz.overlay.md) · [`viz.inset`](viz.inset.md) · [`viz.colorbar`](viz.colorbar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
