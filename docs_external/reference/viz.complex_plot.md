# viz.complex_plot

> `viz.complex_plot(f, x=(lo, hi), y=(lo, hi))`  
> domain coloring of f(z) over the rectangle of the z-plane.

*Module:* `wolfsymb.viz`

## Details

- The expression uses a symbol (any name) as the complex variable. Principal branches: the negative real axis takes the value approached from +i0; sampled seam crossings are omitted. The interpreter covers arithmetic, elementary functions and `re`, `im`, `conjugate`, `abs`, `arg`; Gamma, HPL and MPL are not lowered to the browser and fail at construction. `complex_density` and `complex_contour` choose a component (`re`, `im`, `abs`, `logabs`, `arg`).

## Examples

### Basic examples

```python
fig = viz.complex_plot(z*z, x=(-2, 2), y=(-2, 2))
d = fig.spec.to_dict()
[(p['kind'], p['mode']) for p in d['plots']]
```
```text
= [('field', 'domain-color')]
```

## Related functions

[`viz.re_im`](viz.re_im.md) · [`viz.abs_arg`](viz.abs_arg.md) · [`viz.complex_lab`](viz.complex_lab.md)

## Guides

[Plotting: scripts and wolfsymb.viz](guide-visualization.md)
