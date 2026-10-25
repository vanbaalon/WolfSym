# viz.list_slice_plot

> `viz.list_slice_plot(data, **options)`  
> Slice plane through a supplied uniform scalar grid.

*Module:* `wolfsymb.viz`

## Examples

### Basic examples

```python
fig = viz.list_slice_plot([[[0, 1], [1, 2]], [[1, 2], [2, 3]]])
[n['kind'] for n in fig.spec.to_dict()['three']['nodes']]
```
```text
= ['slice']
```

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
