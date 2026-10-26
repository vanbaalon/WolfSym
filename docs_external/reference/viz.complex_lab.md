# viz.complex_lab

> `viz.complex_lab(expression, *, variable=None, path=None, closed=True, sheet=0, cut_angle=-3.141592653589793, cursor=1, parameters=None, scan=None, xrange=(-2.4, ...)`  
> An offline laboratory for branch cuts: draggable path, independent log/power sheets, linked value views.

*Module:* `wolfsymb.viz`

## Details

- An offline laboratory with draggable paths, linked values and sheet state.
- Native log/power DAGs are lifted along the path. Inverse trig, nonholomorphic heads and arbitrary callbacks are rejected. GPL/HPL adapters have a fixed seed anchor and integrate the existing differential identities locally. ``riemann=True`` opens an optional orbitable sheet view. ``height_component`` is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets to 1–5. GPL/HPL views are explicitly local quadratic continuation ribbons.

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
| `path` |  | `None` | the initial path as a list of complex points (default: the unit circle through 16 vertices; required for a GPL/HPL adapter, starting at its seed base) |
| `closed` |  | `True` | the path is a closed loop |
| `sheet` |  | `0` | starting sheet of the branch points (\|sheet\| <= 16; 0 for a function without branch points) |
| `cut_angle` |  | `-3.141592653589793` | angle of the principal branch cuts (default -pi, the negative real axis); fixed for GPL/HPL adapters |
| `cursor` |  | `1` | index of the path vertex where the value cursor starts |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions (not allowed with a GPL/HPL adapter) |
| `scan` |  | `None` | show the numerical zero/pole scan (default: on for native functions without branch points) |
| `xrange` |  | `'(-2.4, 2.4)'` | (lo, hi) of the visible real axis |
| `yrange` |  | `'(-2.4, 2.4)'` | (lo, hi) of the visible imaginary axis |
| `width` |  | `1100` | figure width in pixels |
| `height` |  | `650` | figure height in pixels |
| `title` |  | `''` | figure title (LaTeX allowed; empty: no title) |
| `theme` |  | `'paper'` | "paper", "explore", "talk" or "dark" |
| `resolution` |  | `80` | cells per axis of the background field |
| `scan_resolution` |  | `12` | cells per axis of the zero/pole scan |
| `riemann` |  | `False` | GPL/HPL adapters have a fixed seed anchor and integrate the existing differential identities locally. ``riemann=True`` opens an optional orbitable sheet view. |
| `height_component` |  | `'im'` | ``height_component`` is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets to 1–5. |
| `sheet_count` |  | `3` | ``height_component`` is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets to 1–5. |

## Related functions

[`viz.abs_arg`](viz.abs_arg.md) · [`viz.gpl_continuation`](viz.gpl_continuation.md) · [`viz.re_im`](viz.re_im.md) · [`viz.hpl_continuation`](viz.hpl_continuation.md) · [`viz.complex_parametric`](viz.complex_parametric.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
