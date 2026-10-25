# viz.surface

> `viz.surface(f, x=(lo, hi), y=(lo, hi), resolution=32)`  
> the surface z = f(x, y).

*Module:* `wolfsymb.viz`

## Details

- Sampled locally; nonfinite and guard-crossing cells remain gaps. `variable_x`, `variable_y` name the variables when symbols are ambiguous. Script: `plot3d`. Lights, camera and clipping: `light3d`, `camera3d`, `clip_plane`.

## Examples

### Basic examples

```python
fig = viz.surface(sin(x)*cos(y), x=(-3, 3), y=(-3, 3))
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['surface']
```

```python
fig = viz.surface(sin(a*x)*cos(y), parameters={a: viz.slider(1, 3, value=1)}, resolution=24)
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['surface']
```

### Options

```python
fig = viz.surface(x*y, variable_x=x, variable_y=y, x=(0, 1), y=(0, 1), label='saddle')
fig.spec.to_dict()['three']['nodes'][0]['label']
```
```text
= saddle
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(-3, 3)'` |  |
| `y` |  | `'(-3, 3)'` |  |
| `parameters` |  | `None` |  |
| `resolution` |  | `32` |  |
| `variable_x` |  | `None` |  |
| `variable_y` |  | `None` |  |
| `label` |  | `None` |  |

## Related functions

[`plot3d`](plot3d.md) · [`viz.parametric_surface`](viz.parametric_surface.md) · [`viz.graphics3d`](viz.graphics3d.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
