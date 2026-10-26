# viz.parametric3d

> `viz.parametric3d([fx, fy, fz], t=(t, lo, hi), resolution=256)`  
> the space curve.
>
> `viz.parametric3d([fx, fy, fz], variable=t)`  
> with the default range 0 to 2 pi.

*Module:* `wolfsymb.viz`

## Details

- The range is `t=(lo, hi)` when the parameter is the free symbol named `t`, `t=(symbol, lo, hi)` for another symbol, or `variable=symbol` with the default range 0 to 2 pi. Surfaces: `viz.parametric_surface`.

## Examples

### Basic examples

```python
fig = viz.parametric3d([cos(t), sin(t), t], t=(t, 0, 6))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['curve']
```

```python
fig = viz.parametric3d([cos(t), sin(t), t], variable=t)
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['curve']
```

### Options

```python
fig = viz.parametric3d([a*cos(t), sin(t), t], variable=t, t=(0, 6), resolution=32, label='helix', parameters={a: viz.slider(0, 2, value=1)})
n = fig.spec.to_dict()['three']['nodes'][0]
(n['label'], n['resolution'], [i['name'] for i in fig.spec.to_dict()['inputs']])
```
```text
= ('helix', 32, ['t', 'a'])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `t` |  | `'(0, 6.283185307179586)'` | parameter range: (lo, hi) of the range, or (symbol, lo, hi) when the variable is not the free symbol of that name |
| `variable` |  | `None` | the variable the operation acts in |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions |
| `resolution` |  | `256` | samples along the curve |
| `label` |  | `''` | legend label (LaTeX allowed) |

## Related functions

[`viz.parametric_surface`](viz.parametric_surface.md) · [`viz.line3d`](viz.line3d.md) · [`viz.surface`](viz.surface.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
