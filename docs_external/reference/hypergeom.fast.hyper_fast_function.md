# hypergeom.fast.hyper_fast_function

> `hyper_fast_function(expr)`  
> a vectorised callable z -> FastResult (the sampling hook of the plots).

*Module:* `wolfsymb.hypergeom.fast`

## Details

- The callable has the attribute `kind` and accepts arrays; it is the sampling hook of viz.hyper_complex_plot and viz.hyper_plot.

## Examples

### Basic examples

```python
f = hyper_fast_function(G)
f(np.array([0.3, 2.0])).values, f.kind
```
```text
= (array([1.04654526+0.j        , 1.09309123-0.47781127j]), '2f1')
```

## Related functions

[`viz.hyper_complex_plot`](viz.hyper_complex_plot.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
