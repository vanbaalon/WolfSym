# hypergeom.fast.hypu_fast

> `hypu_fast(a, b, z, **options)`  
> Tricomi's U(a, b, z) on arrays.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, `max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.
- U: cut (−∞, 0], continuous from above.

## Examples

### Basic examples

```python
hypu_fast(1/2, 1/2, np.array([0.7, 30.0])).values
```
```text
= [0.84493359+0.j 0.17967204+0.j]
```

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
