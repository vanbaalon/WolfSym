# viz.ContinuationAdapter

> `viz.ContinuationAdapter(_json: 'str')`  
> A bounded declarative differential system for complex continuation, never a Python callback.

*Module:* `wolfsymb.viz`

## Details

- A bounded declarative differential system, never a Python callback.

## Examples

### Basic examples

```python
a = viz.hpl_continuation([0, 1])
d = a.to_dict()
d['kind'], d['letters'], d['base'], d['seed']['backend']
```
```text
= ('gpl', [[0.0, 0.0], [1.0, 0.0]], [0.25, 0.1], 'wolfsymb.polylog.G_batch/arb')
```

## Related functions

[`viz.hpl_continuation`](viz.hpl_continuation.md) · [`viz.gpl_continuation`](viz.gpl_continuation.md) · [`viz.complex_lab`](viz.complex_lab.md) · [`viz.abs_arg`](viz.abs_arg.md) · [`viz.re_im`](viz.re_im.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
