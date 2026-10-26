# viz.hyper_plot

> `viz.hyper_plot(F, x=(-1, 0.95))`  
> F along a real interval by the fast path (one line per component).

*Module:* `wolfsymb.viz`

## Details

- Points that fail (pole, no method) are gaps. `viz.plot` of a single hypergeometric head delegates here.
- Returns a Figure (`save('name.html')`, `show()`, `to_svg()`, `spec.to_dict()`).

## Examples

### Basic examples

```python
viz.hyper_plot(G, x=(-3, 3))
```
```text
= Figure(wolfsymb.visual/4, 760×480, f6e22a8d12a2)
```

### Options

```python
viz.hyper_plot(G, x=(-1, 3), samples=60, components=('re', 'im', 'abs'), tol=1e-10,
               threads=1, title='2F1', width=700, height=400, metadata={})
```
```text
= Figure(wolfsymb.visual/4, 700×400, 372826fac6f3)
```

```python
# viz.plot of a head delegates here (Re and Im: the cut z > 1 lies in the interval)
viz.plot(F, z=(-2, 3)).spec.to_dict()['data_context']['delegated_from']
```
```text
= viz.plot
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `'(-1.0, 0.95)'` | the real interval (min, max) |
| `samples` |  | `400` | number of sample points (default 400) |
| `components` |  | `"('re', 'im')"` | the lines drawn: any of 're', 'im', 'abs', 'arg' (default ('re', 'im')) |
| `tol` |  | `1e-10` | relative tolerance of the fast path's error estimate; points above it are recomputed by Arb (default 1e-10) |
| `threads` |  | `None` | worker threads of the fast path (None: automatic for large batches) |
| `title` |  | `None` | the figure title (None: generated from F) |
| `width` |  | `760` | the figure width in pixels |
| `height` |  | `480` | the figure height in pixels |
| `metadata` |  | `None` | a dict of extra entries for the figure's data_context |

## Related functions

[`viz.hyper_complex_plot`](viz.hyper_complex_plot.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
