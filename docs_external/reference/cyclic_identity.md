# cyclic_identity

> `cyclic_identity()`  
> the first Bianchi identity R_abcd + R_acdb + R_adbc = 0, for tensor_head(..., identities=[...]).

*Module:* `wolfsymb.tensor`

## Details

- Identities are lists of (coefficient, permutation): Σ c_j T(idx[perm_j[0]], …) = 0. `tensor_reduce` applies them; `canonicalize_indices` does not.

## Examples

### Basic examples

```python
cyclic_identity()
```
```text
= [(1, (0, 1, 2, 3)), (1, (0, 2, 3, 1)), (1, (0, 3, 1, 2))]
```

## Related functions

[`tensor_reduce`](tensor_reduce.md) · [`riemann_symmetry`](riemann_symmetry.md)

## Guides

[Indexed tensors](guide-tensors.md)
