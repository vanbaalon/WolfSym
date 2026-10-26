# hypergeom.fast.hyp1f1_fast

> `hyp1f1_fast(a, b, z, **options)`  
> Kummer's 1F1(a; b; z) on arrays.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, `max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.
- 1F1 is entire in z; large |z| by DLMF 13.7.2, Re z < 0 by Kummer's transformation.

## Examples

### Basic examples

```python
# 1F1(1; 2; z) = (e^z - 1)/z
w = np.array([0.5, -30.0, 40 + 3j])
np.max(np.abs(hyp1f1_fast(1, 2, w).values / ((np.exp(w) - 1) / w) - 1))
```
```text
= 1.1102230246251565e-16
```

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
