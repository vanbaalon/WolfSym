# hypergeom.fast.hyppfq_fast

> `hyppfq_fast(a_list, b_list, z, **options)`  
> pFq on arrays.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, `max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.
- (p, q) = (0, 1), (1, 1), (2, 1) go to the dedicated kinds; q+1Fq beyond |z| = 0.75 by the expansion at infinity or ODE transport; p > q + 1 non-terminating is `unsupported`.

## Examples

### Basic examples

```python
hyppfq_fast([1/2, 1/4, 1/3], [3/2, 7/4], np.array([0.5, -0.9])).values
```
```text
= [1.00881494+0.j 0.98754319+0.j]
```

```python
hyppfq_fast([-3, 1/4, 1/3], [3/2], 7.0).method_names()
```
```text
= terminating
```

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
