# hypergeom.fast.hyp2f1_fast

> `hyp2f1_fast(a, b, c, z, **options)`  
> 2F1(a, b; c; z) on arrays.

*Module:* `wolfsymb.hypergeom.fast`

## Details

- A thin wrapper of hyper_fast with the kind fixed; options (`regularized`, `tol`, `fallback`, `threads`, `max_prec`, ...) are passed through. Returns a FastResult; branches as the heads.
- 2F1: cut (1, ∞), continuous from below (as Mathematica).

## Examples

### Basic examples

```python
hyp2f1_fast(1/3, 1/2, 5/4, np.linspace(-0.9, 0.9, 4)).values
```
```text
= [0.91181082+0.j 0.96453753+0.j 1.04654526+0.j 1.25405973+0.j]
```

## Related functions

[`hypergeom.fast.hyper_fast`](hypergeom.fast.hyper_fast.md)

## Guides

[Hypergeometric functions: fast batches, plots and visual analysis](guide-hypergeometric-visual.md)
