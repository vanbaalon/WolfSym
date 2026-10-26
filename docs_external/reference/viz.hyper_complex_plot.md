# viz.hyper_complex_plot

> `viz.hyper_complex_plot(F, x=(-2.5, 2.5), y=(-2, 2))`  
> the principal branch of a hypergeometric head over a rectangle (domain coloring by default), sampled by the fast path, with the singular points and the principal cuts.

*Module:* `wolfsymb.viz`

## Details

- Points whose fast estimate exceeds `tol` are recomputed by Arb; points that reach neither (poles, no method) stay blank. `data_context` records the counts of statuses and routes.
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
    cuts=True, singular=False, title='U', width=760, height=600)
fig.spec.to_dict()['plots'][0]['mode']
```
```text
= density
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
| `x` |  | `'(-2.5, 2.5)'` |  |
| `y` |  | `'(-2.0, 2.0)'` |  |
| `resolution` |  | `80` |  |
| `component` |  | `'phase'` | ``component``: "phase" (domain coloring), "abs", "logabs", "re", "im" or "arg". |
| `tol` |  | `1e-10` | Points whose fast estimate exceeds ``tol`` are recomputed by Arb; points that reach neither (or poles) stay blank. |
| `threads` |  | `None` |  |
| `cuts` |  | `True` | ``cuts``/``singular`` draw the principal cuts and the singular points of the ODE. |
| `singular` |  | `True` | ``cuts``/``singular`` draw the principal cuts and the singular points of the ODE. |
| `title` |  | `None` |  |
| `width` |  | `760` |  |
| `height` |  | `600` |  |

## Related functions

[`viz.hyper_plane`](viz.hyper_plane.md) · [`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
