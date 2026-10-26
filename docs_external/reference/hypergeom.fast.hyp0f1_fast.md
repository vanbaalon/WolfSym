# hypergeom.fast.hyp0f1_fast

> `hyp0f1_fast(b, z, **options)`  
> 0F1(; b; z) on arrays.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, `max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.
- 0F1 is entire in z; large |z| by the Hankel expansion of I_(b−1)(2√z).

## Examples

### Basic examples

```python
# 0F1(; 1/2; z) = cosh(2 sqrt z)
w = np.array([2.0, -200.0, 150 + 40j])
np.max(np.abs(hyp0f1_fast(0.5, w).values / np.cosh(2 * np.sqrt(w)) - 1))
```
```text
= 6.661338147750939e-16
```

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
