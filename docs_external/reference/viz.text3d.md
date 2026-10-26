# viz.text3d

> `viz.text3d(text, position, *, math=True, occlude=True, font_size=15, **options)`  
> Text (plain or TeX) projected from a world-space anchor.

*Module:* `wolfsymb.viz`

## Details

- Every 3D primitive takes `name`, `label`, `color`, `opacity`, `wireframe`, `size`, `width`, `transform` (a `viz.Transform3D`) and `metadata`; positions are in scene units. Show primitives with `viz.graphics3d([...])`.

## Examples

### Basic examples

```python
[n['kind'] for n in viz.graphics3d([viz.text3d('a', (0, 0, 0))]).spec.to_dict()['three']['nodes']]
```
```text
= ['text']
```

### Options

```python
n = viz.graphics3d([viz.text3d('x', (0, 0, 0), math=False, occlude=False, font_size=20)]).spec.to_dict()['three']['nodes'][0]
(n['math'], n['occlude'], n['font_size'])
```
```text
= (False, False, 20)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `math` |  | `True` | typeset the text as LaTeX math (False: plain text) |
| `occlude` |  | `True` | hide the label when scene geometry is in front of it |
| `font_size` |  | `15` | font size in pixels |

## Related functions

[`viz.polygon3d`](viz.polygon3d.md) · [`viz.group3d`](viz.group3d.md) · [`viz.cone`](viz.cone.md) · [`viz.cylinder`](viz.cylinder.md) · [`viz.cuboid`](viz.cuboid.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
