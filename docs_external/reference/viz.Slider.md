# viz.Slider

> `viz.Slider(minimum: 'float', maximum: 'float', value: 'float', step: 'float | None')`  
> A bounded numeric control value (minimum, maximum, value, step); made by `slider`.

*Module:* `wolfsymb.viz`

## Details

- Made by `slider(minimum, maximum, value=..., step=...)`; used as a value in `parameters=`.

## Examples

### Basic examples

```python
viz.Slider(0, 1, 0.5, None)
```
```text
= Slider(minimum=0, maximum=1, value=0.5, step=None)
```

## Related functions

[`slider`](slider.md) · [`viz.selector`](viz.selector.md) · [`viz.ColorBar`](viz.ColorBar-class.md) · [`viz.Selector`](viz.Selector-class.md) · [`viz.colorbar`](viz.colorbar.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
