# viz.Selector

> `viz.Selector(minimum: 'float', maximum: 'float', value: 'float', step: 'float | None', choices: tuple)`  
> A finite numeric choice control (values, optional labels); the value of `selector`.

*Module:* `wolfsymb.viz`

## Details

- Made by `viz.selector(values, labels=..., value=...)`; used as a value in `parameters=`.

## Examples

### Basic examples

```python
s = viz.selector([1, 2, 4], labels=['one', 'two', 'four'])
s.minimum, s.maximum, s.value, [c['label'] for c in s.choices]
```
```text
= (1.0, 4.0, 1.0, ['one', 'two', 'four'])
```

## Related functions

[`viz.selector`](viz.selector.md) · [`viz.locator`](viz.locator.md) · [`viz.Slider`](viz.Slider.md) · [`viz.probe`](viz.probe.md) · [`slider`](slider.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
