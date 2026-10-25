# viz.complex_lab

> `viz.complex_lab(expression, *, variable=None, path=None, closed=True, sheet=0, cut_angle=-3.141592653589793, cursor=1, parameters=None, scan=None, xrange=(-2.4, ...)`  
> An offline laboratory for branch cuts: draggable path, independent log/power sheets, linked value views.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.complex_lab(log(z))
fig.spec.to_dict()['schema']
```
```text
= wolfsymb.visual/4
```

### Options

```python
w = symbols('w')[0]
fig = viz.complex_lab(log(w), variable=w, path=[(1, 0), (0, 1), (-1, 0)], closed=False, sheet=1)
c = fig.spec.to_dict()['complex_analysis']['initial']
(c['path'], c['closed'], c['sheets'])
```
```text
= ([[1, 0], [0, 1], [-1, 0]], False, [1])
```

```python
fig = viz.complex_lab(log(z), cut_angle=1.0, cursor=0.5, scan=False, scan_resolution=8, resolution=40)
ca = fig.spec.to_dict()['complex_analysis']
(ca['initial']['cut_angle'], ca['initial']['cursor'], ca['resolution'], ca['scan_resolution'])
```
```text
= (1.0, 0.5, 40, 8)
```

```python
fig = viz.complex_lab(log(z), xrange=(-3, 3), yrange=(-2, 2), width=900, height=700, title='log', theme='dark')
d = fig.spec.to_dict()
(d['domain'], d['yrange'], (d['width'], d['height']), d['title'], d['theme'])
```
```text
= ([-3, 3], [-2, 2], (900, 700), 'log', 'dark')
```

```python
fig = viz.complex_lab(log(z) + a, parameters={a: viz.slider(0, 3, value=1)}, riemann=True, height_component='re', sheet_count=2)
r = fig.spec.to_dict()['complex_analysis']['initial']['riemann']
(r['enabled'], r['component'], r['sheets'])
```
```text
= (True, 're', 2)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable the operation acts in |
| `path` |  | `None` |  |
| `closed` |  | `True` |  |
| `sheet` |  | `0` |  |
| `cut_angle` |  | `-3.141592653589793` |  |
| `cursor` |  | `1` |  |
| `parameters` |  | `None` |  |
| `scan` |  | `None` |  |
| `xrange` |  | `'(-2.4, 2.4)'` |  |
| `yrange` |  | `'(-2.4, 2.4)'` |  |
| `width` |  | `1100` |  |
| `height` |  | `650` |  |
| `title` |  | `''` |  |
| `theme` |  | `'paper'` |  |
| `resolution` |  | `80` |  |
| `scan_resolution` |  | `12` |  |
| `riemann` |  | `False` | GPL/HPL adapters have a fixed seed anchor and integrate the existing differential identities locally. ``riemann=True`` opens an optional orbitable sheet view. |
| `height_component` |  | `'im'` | ``height_component`` is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets to 1–5. |
| `sheet_count` |  | `3` | ``height_component`` is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets to 1–5. |

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
