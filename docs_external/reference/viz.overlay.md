# viz.overlay

> `viz.overlay(fig1, fig2, ..., shared_parameters=True, variable="position")`  
> figures in one coordinate system.

*Module:* `wolfsymb.viz`

## Details

- Variables bind by position (`variable='identity'` requires the same symbol). At most eight curves; scene and curve ids are namespaced. Mathematica: `Show` (not aliased). Script: `overlayPlot`.

## Examples

### Basic examples

```python
a = viz.plot(sin(x), x=(0, 6))
b = viz.plot(cos(x), x=(0, 6))
fig = viz.overlay(a, b)
d = fig.spec.to_dict()
(d['schema'], len(d['layers']))
```
```text
= ('wolfsymb.visual/2', 2)
```

### Options

```python
a = symbols('a')[0]
f1 = viz.plot(a*sin(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
f2 = viz.plot(a*cos(x), x=(0, 6), parameters={a: viz.slider(0, 3, value=1)})
[len(viz.overlay(f1, f2, shared_parameters=s).spec.to_dict()['inputs']) for s in (True, False)]
```
```text
= [2, 3]
```

```python
f1 = viz.plot(sin(x), x=(0, 6))
f2 = viz.plot(cos(x), x=(0, 6))
fig = viz.overlay(f1, f2, variable='identity', title='both')
fig.spec.to_dict()['title']
```
```text
= both
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `shared_parameters` |  | `True` | Parameter controls share only matching identities and settings; shared_parameters=False isolates them. |
| `variable` |  | `'position'` | Use variable='identity' to require the same native independent symbol. |
| `title` |  | `None` | figure title (LaTeX allowed; empty: no title) |

## Related functions

[`overlayPlot`](overlayPlot.md) · [`viz.grid`](viz.grid.md) · [`viz.inset`](viz.inset.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
