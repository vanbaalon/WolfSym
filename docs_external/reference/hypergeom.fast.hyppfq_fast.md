# hypergeom.fast.hyppfq_fast

> `hyppfq_fast(a_list, b_list, z, **options)`  
> pFq on arrays.

*Module:* `wolfsymb.hypergeom.fast`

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
