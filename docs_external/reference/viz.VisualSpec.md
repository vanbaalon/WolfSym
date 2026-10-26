# viz.VisualSpec

> `viz.VisualSpec(_json: 'str')`  
> The immutable canonical JSON value of a figure; `to_dict()` returns a copy, `to_json()` the text.

*Module:* `wolfsymb.viz`

## Details

- An immutable canonical JSON value; ``to_dict`` always returns a copy.

## Examples

### Basic examples

```python
viz.plot(sin(x), x=(0, 1)).spec.to_json()[:40]
```
```text
= {"domain":[0.0,1.0],"height":500,"inputs
```

## Related functions

[`viz.Figure`](viz.Figure.md) · [`viz.large_list_plot`](viz.large_list_plot.md) · [`viz.large_heatmap`](viz.large_heatmap.md) · [`viz.unpack_data`](viz.unpack_data.md) · [`viz.verify_publication`](viz.verify_publication.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
