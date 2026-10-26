# matrix_dot

> `matrix_dot(left, right, compact=None)`  
> exact last/first-axis contraction of arrays.

*Module:* `wolfsymb`

## Details

- Contracts the last axis of the left array with the first axis of the right. This supports matrix products, vectors and coefficient tensors. Scalar contraction returns an Expr. Any sparse input keeps array output sparse.
- If either operand is a PackedMatrix, rank-two rational products remain packed. Use packed_matrix once before a sequence and normal only when scalar expressions are needed. Dense rational rank-two results with at least 256 entries are compact automatically; compact=False retains list output. Bounded integer list products also use the exact GEMM kernel, but still pay per-entry Expr allocation.
- Mismatched dimensions reject. Dense rational native operations allow at most 1100000 list slots per matrix and 1100000000 multiply-adds per product. The generic sparse/symbolic contraction retains its 200000-entry fill and 2000000-operation caps; SparseArray.normal still defaults to 100000 list slots.

## Examples

### Basic examples

```python
matrix_dot([[1,2],[3,4]], [x,y])
```
```text
= [x + 2 * y, 3 * x + 4 * y]
```

```ws
dot({{1,2},{3,4}}, {x,y})
```
```text
{x + 2 * y, 3 * x + 4 * y}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `compact` |  | `None` | ``normal(result)`` materializes lists; ``compact=False`` forces list output. ``compact=True`` requests packed storage for any eligible rank-two result. |

## Related functions

[`coefficient_arrays`](coefficient_arrays.md) · [`matrix_transpose`](matrix_transpose.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
