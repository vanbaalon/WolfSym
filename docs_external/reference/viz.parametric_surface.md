# viz.parametric_surface

> `viz.parametric_surface([fx, fy, fz], u=(lo, hi), v=(lo, hi))`  
> the surface (fx, fy, fz)(u, v).

*Module:* `wolfsymb.viz`

## Details

- Variable symbols are found by `variable_u`/`variable_v` when needed; the same Mathematica name also covers `viz.parametric3d`.

## Examples

### Basic examples

```python
fig = viz.parametric_surface([cos(u)*sin(v), sin(u)*sin(v), cos(v)], u=(0, 2*pi), v=(0, pi))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['parametric_surface']
```

### Options

```python
fig = viz.parametric_surface([u, v, a*u*v], variable_u=u, variable_v=v, u=(0, 1), v=(0, 1), resolution=8, label='S', parameters={a: viz.slider(0, 3, value=1)})
n = fig.spec.to_dict()['three']['nodes'][0]
(n['label'], [i['name'] for i in fig.spec.to_dict()['inputs']])
```
```text
= ('S', ['u', 'a'])
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `u` |  | `'(0, 6.283185307179586)'` | range of the first parameter: (lo, hi) of the range, or (symbol, lo, hi) when the variable is not the free symbol of that name |
| `v` |  | `'(0, 3.141592653589793)'` | range of the second parameter: (lo, hi) of the range, or (symbol, lo, hi) when the variable is not the free symbol of that name |
| `parameters` |  | `None` | a mapping symbol -> `viz.slider(...)`, `viz.selector(...)` or a fixed number for the parameters of the expressions |
| `resolution` |  | `32` | grid points per parameter axis |
| `variable_u` |  | `None` | the native symbol used as u (default: the free symbol named u) |
| `variable_v` |  | `None` | the native symbol used as v (default: the free symbol named v) |
| `label` |  | `''` | legend label (LaTeX allowed) |

## Related functions

[`viz.parametric3d`](viz.parametric3d.md) · [`viz.surface`](viz.surface.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
