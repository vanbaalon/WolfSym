# viz.gpl_continuation

> `viz.gpl_continuation(letters, *, base=(0.25+0.1j), digits=30)`  
> Seed G(a1, ..., an; z) and every suffix with the core ball evaluator for continuation along a path.

*Module:* `wolfsymb.viz`

## Details

- Seed G(a1,...,an; z) and every suffix with the existing core ball evaluator.
- The exported browser integrates dG(a,w;z)/dz = G(w;z)/(z-a). Seeds are rounded to float64; continued values are numerical estimates.

## Examples

### Options

```python
c = viz.gpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()
(c['base'], c['seed']['digits'], c['label'])
```
```text
= ([0.5, 0.1], 20, '-H_{0, 1}\\left(z\\right)')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `'(0.25+0.1j)'` | seed point at which the core evaluates G and its suffixes; it must avoid every letter |
| `digits` |  | `30` | correct significant digits of numerical results |

## Related functions

[`viz.complex_lab`](viz.complex_lab.md) · [`viz.hpl_continuation`](viz.hpl_continuation.md) · [`viz.abs_arg`](viz.abs_arg.md) · [`viz.ContinuationAdapter`](viz.ContinuationAdapter.md) · [`viz.re_im`](viz.re_im.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
