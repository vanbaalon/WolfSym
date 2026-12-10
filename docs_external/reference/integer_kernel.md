# integer_kernel

> `integer_kernel(A)`  
> a Z-basis of { z in Z^r : z.A = 0 } (rows).
>
> `integer_kernel(A, reduce=True)`  
> the same basis LLL-reduced, for short relations.

*Module:* `wolfsymb`

## Details

- The rows of the unimodular U of hermite_decomposition(A) below the rank: a basis of the saturated kernel lattice (no index to remove). reduce=True costs an LLL of the kernel's dimension.
- The first step of an integer-relation search on exact data.

## Examples

### Basic examples

```python
integer_kernel([[2, 4, 6], [1, 2, 3], [3, 1, 0], [5, 3, 3]])
```
```text
= [[-1, 2, 0, 0]]
```

```python
integer_kernel([[1], [2], [3], [4]], reduce=True)
```
```text
= [[-1, -1, 1, 0], [-1, 0, -1, 1], [-1, 1, 1, -1]]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `reduce` |  | `False` | reduce=True LLL-reduces the basis (FLINT), for short relations; it costs an LLL of the kernel's dimension. |

## Related functions

[`congruence_kernel`](congruence_kernel.md) · [`null_space`](null_space.md) · [`hermite_decomposition`](hermite_decomposition.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
