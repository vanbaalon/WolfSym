# viz.path

> `viz.path(commands, **options)`  
> A path of typed commands M, L, Q, C, Z (raw SVG path strings are refused).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
[s['kind'] for s in viz.graphics([viz.path([('M', 0, 0), ('L', 1, 1), ('Z',)])], x=(-2, 2), y=(-2, 2)).spec.to_dict()['scene']]
```
```text
= ['path']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
