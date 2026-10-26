# viz.hpl_continuation

> `viz.hpl_continuation(word, *, base=(0.25+0.1j), digits=30)`  
> The same for HPL a-notation letters (-1, 0, 1), using H(w) = (-1)^count(1) G(w).

*Module:* `wolfsymb.viz`

## Details

- HPL a-notation (-1,0,1), using H(w)=(-1)^count(1) G(w).

## Examples

### Options

```python
c = viz.hpl_continuation([0, 1], base=0.5 + 0.1j, digits=20).to_dict()
(c['base'], c['seed']['digits'], c['label'])
```
```text
= ([0.5, 0.1], 20, 'H_{0, 1}\\left(z\\right)')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `'(0.25+0.1j)'` | seed point at which the core evaluates the HPL and its suffixes; it must avoid 0 and +-1 |
| `digits` |  | `30` | correct significant digits of numerical results |

## Related functions

[`viz.gpl_continuation`](viz.gpl_continuation.md) · [`viz.ContinuationAdapter`](viz.ContinuationAdapter.md) · [`viz.complex_lab`](viz.complex_lab.md) · [`viz.abs_arg`](viz.abs_arg.md) · [`viz.re_im`](viz.re_im.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
