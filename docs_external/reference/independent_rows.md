# independent_rows

> `independent_rows(matrix, modulus=None)`  
> zero-based indices of the first maximal set of independent rows, by elimination modulo a prime.
>
> `independent_rows((rows, cols, values, (m, n)))`  
> the same from zero-based triplets of Python ints or rationals, with no per-entry objects.

*Module:* `wolfsymb`

## Details

- The first step for an overdetermined system: keep the selected rows, then solve exactly. Rows independent modulo p are independent over Q, so the selection is always independent; it spans every row unless p divides a minor of the rank (default p = 2^61-1; pass another prime to double-check). A denominator divisible by p raises.
- The matrix may have up to 60000000 entries (words of the modular copy). On a 12966 x 1552 bootstrap system of rank 1230 the selection cut the exact problem tenfold.

## Examples

### Basic examples

```python
independent_rows([[1,2,3],[2,4,6],[0,1,1],[1,3,4]])
```
```text
= [0, 2]
```

```python
independent_rows(([0,1,2], [0,0,1], [1,2,1], (3,2)))
```
```text
= [0, 2]
```

```python
independent_rows([[1,2],[2,4],[0,1]], modulus=101)
```
```text
= [0, 2]
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modulus` |  | `None` | a prime p: compute over F_p (None: over Q or Q(i)) |

## Related functions

[`matrix_rank`](matrix_rank.md) · [`null_space`](null_space.md) · [`linear_solve`](linear_solve.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
