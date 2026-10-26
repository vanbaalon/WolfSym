# viz.ColorBar

> `viz.ColorBar(_json: 'str')`  
> A declared continuous scalar color mapping; the value of `colorbar`.

*Module:* `wolfsymb.viz`

## Details

- Made by `viz.colorbar(minimum, maximum, label=..., colors=..., panels=...)`; passed to `viz.grid` and `viz.inset` through `colorbars=`.

## Examples

### Basic examples

```python
viz.colorbar(0, 1, label=r'|f|').to_dict()
```
```text
= {'colors': ['#3067c9', '#f7f9fc', '#b94d31'], 'domain': [0, 1], 'label': '|f|', 'panels': []}
```

## Related functions

[`viz.colorbar`](viz.colorbar.md) · [`slider`](slider.md) · [`viz.inset`](viz.inset.md) · [`viz.Slider`](viz.Slider.md) · [`viz.overlay`](viz.overlay.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
