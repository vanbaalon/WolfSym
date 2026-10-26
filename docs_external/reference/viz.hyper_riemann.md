# viz.hyper_riemann

> `viz.hyper_riemann(F, sheets=3)`  
> a Riemann-sheet view: the complex laboratory (viz.complex_lab with riemann=True) for an elementary closed form, else 3D sheets from the certified monodromy and FP64 transport.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
viz.hyper_riemann(F).spec.to_dict()['data_context']
```
```text
= {'closed_form': '-log(1 - z) / z', 'function': '{}_{2}F_{1}\\left(1, 1; 2; z\\right)', 'kind': 'hypergeometric Riemann sheets', 'method': 'complex_lab'}
```

```python
fig = viz.hyper_riemann(G, resolution=13, sheets=2)
[n['name'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['sheet 0', 'sheet 1', 'singular axis', 'singular axis']
```

### Options

```python
fig = viz.hyper_riemann(G, around=1, sheets=2, component='re', x=(-1, 2), y=(-1, 1),
    resolution=11, path=ContinuationPath.circle(centre=1, through=rational(1, 2), vertices=8),
    basepoint=rational(1, 2), digits=15, method='transport', clip=(-3, 3), title='G')
fig.spec.to_dict()['data_context']['slits']
```
```text
= [[0.0, 0.0, -1.0, 0.0], [1.0, 0.0, 1.0, 0.0]]
```

### Scripts

```ws
u = hyperRiemann(hypergeometric2F1(1/3, 1/2, 5/4, z), 1)
```
```text
u = Figure(wolfsymb.visual/5, 840×600, 12cc7197c72b)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `around` |  | `None` | ``method="transport"``: ``sheets`` sheets F_k (k = 0, 1, ...; loops around ``around``) from sheet_values as 3D meshes (height = Re, Im or \|F\| by ``component``; color = sheet) over the slit plane, with the continuation path lifted onto its sheets. |
| `sheets` |  | `3` | ``method="lab"``: the complex laboratory of viz.complex_lab with ``riemann=True`` on F's elementary closed form (hyper_simplify), with ``path`` (complex points) and ``sheets`` (1-5) -- the existing log/power sheet machinery. |
| `component` |  | `'im'` | ``method="transport"``: ``sheets`` sheets F_k (k = 0, 1, ...; loops around ``around``) from sheet_values as 3D meshes (height = Re, Im or \|F\| by ``component``; color = sheet) over the slit plane, with the continuation path lifted onto its sheets. |
| `x` |  | `'(-2.0, 3.0)'` |  |
| `y` |  | `'(-2.0, 2.0)'` |  |
| `resolution` |  | `33` |  |
| `path` |  | `None` | ``method="lab"``: the complex laboratory of viz.complex_lab with ``riemann=True`` on F's elementary closed form (hyper_simplify), with ``path`` (complex points) and ``sheets`` (1-5) -- the existing log/power sheet machinery. |
| `basepoint` |  | `None` |  |
| `digits` |  | `20` | correct significant digits of numerical results |
| `method` |  | `'auto'` | ``method="lab"``: the complex laboratory of viz.complex_lab with ``riemann=True`` on F's elementary closed form (hyper_simplify), with ``path`` (complex points) and ``sheets`` (1-5) -- the existing log/power sheet machinery. |
| `clip` |  | `None` |  |
| `title` |  | `None` |  |

## Algorithms and credits

- Knots of a path: the principal germ at the first vertex (hyper_germ), then the certified transition matrix of
  each segment (cpp/holonomic Taylor transport with majorant tail bounds) applied to the jet in exact ball
  arithmetic; the dense curve between knots is an FP64 RK4 integration of the ODE started at each knot.
- Sheets: F_k(z) = e₀ Φ(b → z) T^k Y_F(b) with the certified jet monodromy T at the base point b and the FP64
  fundamental matrix Φ along the segment b → z, over the plane slit along the rays from the singular points away
  from b (for 2F1 at b = 1/2: the principal cuts).
- Winding words: the reduced word of ray crossings (hypergeom.ContinuationPath.word).

## Related functions

[`viz.complex_lab`](viz.complex_lab.md) · [`viz.hyper_sheets`](viz.hyper_sheets.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
