# viz.hyper_plot

> `viz.hyper_plot(F, x=(-1, 0.95))`  
> F along a real interval by the fast path (one line per component).

*Module:* `wolfsymb.viz`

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
| `x` |  | `'(-1.0, 0.95)'` |  |
| `samples` |  | `400` |  |
| `components` |  | `"('re', 'im')"` |  |
| `tol` |  | `1e-10` |  |
| `threads` |  | `None` |  |
| `title` |  | `None` |  |
| `width` |  | `760` |  |
| `height` |  | `480` |  |
| `metadata` |  | `None` |  |

## Related functions

[`viz.hyper_complex_plot`](viz.hyper_complex_plot.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
