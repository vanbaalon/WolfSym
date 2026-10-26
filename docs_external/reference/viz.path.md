# viz.path

> `viz.path(commands, **options)`  
> A path of typed commands M, L, Q, C, Z (raw SVG path strings are refused).

*Module:* `wolfsymb.viz`

## Details

- Typed M/L/Q/C/Z commands; raw SVG path strings are never accepted.

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.path([('M', 0, 0), ('L', 1, 1), ('Z',)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['path']
```

## Related functions

[`viz.disk`](viz.disk.md) · [`viz.bezier`](viz.bezier.md) · [`viz.ellipse`](viz.ellipse.md) · [`viz.text`](viz.text.md) · [`viz.circle`](viz.circle.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
