# viz.inset

> `viz.inset(base, detail, bounds=(.55, .08, .4, .55))`  
> a detail figure inside the base plot area.

*Module:* `wolfsymb.viz`

## Details

- `bounds=(left, bottom, width, height)` are fractions of the base plot rectangle. The inset is an opaque obstacle for label placement; compact panels need 160 x 140 pixels.

## Examples

### Basic examples

```python
a = viz.plot(sin(x), x=(0, 6))
fig = viz.inset(a, viz.plot(sin(x), x=(0, 1)))
len(fig.spec.to_dict()['panels'])
```
```text
= 2
```

### Options

```python
base = viz.plot(sin(x), x=(0, 6))
detail = viz.plot(sin(x), x=(0, 1))
fig = viz.inset(base, detail, bounds=(0.1, 0.1, 0.4, 0.4), legend='none', title='zoom')
d = fig.spec.to_dict()
[(p['id'], p['rect']) for p in d['panels']]
```
```text
= [('main', [16, 48, 840, 500]), ('detail', [171, 301, 292, 146])]
```

```python
a = symbols('a')[0]
base = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
detail = viz.plot(a*sin(x), x=(0, 1), parameters={a: viz.slider(0, 3, value=1)})
[len(viz.inset(base, detail, shared_parameters=s).spec.to_dict()['bindings']) for s in (True, False)]
```
```text
= [1, 2]
```

```python
h = viz.heatmap([[1, 2], [3, 4]], show_colorbar=False)
bar = viz.colorbar(0, 4, panels=['main'])
fig = viz.inset(h, h, colorbars=[bar])
fig.spec.to_dict()['colorbars']
```
```text
= [{'colors': ['#3067c9', '#f7f9fc', '#b94d31'], 'domain': [0, 4], 'label': '', 'panels': ['main']}]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bounds` |  | `'(0.55, 0.08, 0.4, 0.55)'` | bounds=(left,bottom,width,height) in the base plot area. |
| `shared_parameters` |  | `True` | controls with the same parameter identity and settings drive both panels together |
| `legend` |  | `'shared'` | "shared" (one legend under the document), "panel" or "none" |
| `title` |  | `''` | figure title (LaTeX allowed; empty: no title) |
| `colorbars` |  | `'()'` | additional `viz.colorbar(...)` values drawn under the document |

## Related functions

[`viz.grid`](viz.grid.md) · [`viz.overlay`](viz.overlay.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
