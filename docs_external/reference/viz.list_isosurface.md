# viz.list_isosurface

> `viz.list_isosurface(data, **options)`  
> Isosurface of a supplied uniform scalar grid at `level`.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_isosurface([[[0, 1], [1, 2]], [[1, 2], [2, 3]]], level=1)
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['implicit']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
