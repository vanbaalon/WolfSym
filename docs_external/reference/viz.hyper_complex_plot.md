# viz.hyper_complex_plot

> `viz.hyper_complex_plot(F, x=(-2.5, 2.5), y=(-2, 2))`  
> the principal branch of a hypergeometric head over a rectangle (domain coloring by default), sampled by the fast path, with the singular points and the principal cuts.

*Module:* `wolfsymb.viz`

## Details

- Points whose fast estimate exceeds `tol` are recomputed by Arb; points that reach neither (poles, no method) stay blank. `data_context` records the counts of statuses and routes (plus `metadata`). q+1Fq (3F2, 4F3, …) fills the whole plane.
- `viz.complex_plot` / `viz.complex_density` of a single hypergeometric head with numeric parameters and a symbolic argument delegate to this function (the browser cannot evaluate the heads); `viz.plot` of such a head delegates to `hyper_plot`.
- The scene marks each singular point of the ODE (metadata: branch point of the principal branch or not, local exponents) and each principal cut (dashed).

## Examples

### Basic examples

```python
fig = viz.hyper_complex_plot(F, x=(-2, 3), y=(-2, 2), resolution=40)
fig.spec.to_dict()['data_context']['status']
```
```text
= {'arb': 0, 'fast': 1280, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0}
```

```python
[n['metadata'] for n in fig.spec.to_dict()['scene'] if n['metadata'].get('kind') == 'singular_point']
```
```text
= [{'branch_point': False, 'kind': 'singular_point', 'local_exponents': ['0', '-1'], 'point': '0'}, {'branch_point': True, 'kind': 'singular_point', 'local_exponents': ['0', '0'], 'point': '1'}]
```

### Options

```python
fig = viz.hyper_complex_plot(hypergeometricU(rational(1, 3), rational(1, 2), z),
    x=(-3, 3), y=(-2, 2), resolution=24, component='abs', tol=1e-9, threads=1,
    cuts=True, singular=False, title='U', width=760, height=600,
    metadata={'note': 'example'})
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= density
```

```python
# delegation: viz.complex_plot of a head is drawn here (3F2 fills the plane)
P = hypergeometricPFQ([rational(1, 3), rational(1, 2), rational(1, 4)], [rational(3, 2), rational(7, 4)], z)
viz.complex_plot(P, x=(-3, 3), y=(-3, 3), resolution=24).spec.to_dict()['data_context']['status']
```
```text
= {'arb': 0, 'fast': 576, 'inexact': 0, 'nonfinite': 0, 'unsupported': 0}
```

### Scripts

```ws
p = hyperPlot(hypergeometric2F1(1/3, 1/2, 5/4, z), {-2, 2}, {-1, 1})
```
```text
p = Figure(wolfsymb.visual/4, 760×600, f343afa7378a)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(-2.5, 2.5)'` | the real-part range (min, max) of the sampled rectangle |
| `y` |  | `'(-2.0, 2.0)'` | the imaginary-part range (min, max) of the sampled rectangle |
| `resolution` |  | `80` | grid points per axis |
| `component` |  | `'phase'` | ``component``: "phase" (domain coloring), "abs", "logabs", "re", "im" or "arg". |
| `tol` |  | `1e-10` | Points whose fast estimate exceeds ``tol`` are recomputed by Arb; points that reach neither (or poles) stay blank. |
| `threads` |  | `None` | worker threads of the fast path (None: automatic for large batches) |
| `cuts` |  | `True` | ``cuts``/``singular`` draw the principal cuts and the singular points of the ODE. |
| `singular` |  | `True` | ``cuts``/``singular`` draw the principal cuts and the singular points of the ODE. |
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `760` | the figure width in pixels |
| `height` |  | `600` | the figure height in pixels |
| `metadata` |  | `None` | The figure's data_context records the counts of statuses and routes (plus ``metadata``, a dict of extra entries). |

## Related functions

[`viz.hyper_plane`](viz.hyper_plane.md) · [`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
