# matrix_transpose

> `matrix_transpose(matrix)`  
> transposes a rank-two exact matrix, retaining sparse storage.

*Module:* `wolfsymb`

## Examples

### Basic examples

```python
matrix_transpose([[1,2,3],[4,5,6]])
```
```text
= [[1, 4], [2, 5], [3, 6]]
```

```ws
normal(transpose(sparseArray({{1,2}->3}, {2,3})))
```
```text
{{0, 0}, {3, 0}, {0, 0}}
```

## Related functions

[`matrix_dot`](matrix_dot.md) · [`SparseArray`](SparseArray.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
