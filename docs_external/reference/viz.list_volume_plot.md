# viz.list_volume_plot

> `viz.list_volume_plot(data, **options)`  
> Volume rendering of a supplied uniform grid in [z][y][x] order (`None` marks missing samples).

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_volume_plot([[[0, 1], [1, 2]], [[1, 2], [2, 3]]])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['volume']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
