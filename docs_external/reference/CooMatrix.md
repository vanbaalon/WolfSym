# CooMatrix

> `CooMatrix(rows, cols, values, shape)`  
> an exact rational matrix as zero-based triplets, packed straight into FLINT by the exact linear-algebra routines.
>
> `c.to_sparse(max_entries=None)`  
> the SparseArray, repeated positions summed.

*Module:* `wolfsymb`

## Details

- rows, cols and values are lists (numpy arrays are converted with tolist()). Values are Python ints of any size, fractions.Fraction or exact rational numbers; repeated positions add up. The object is immutable.
- matrix_rank, row_reduce, null_space, linear_solve and independent_rows read the lists directly: no WolfSymb object is made per entry, so an 8.7e6-entry system costs its Python ints only. Results are SparseArrays. Entries outside Q (Gaussian or symbolic) fall back to the general engine through to_sparse().
- On a 12966 x 1552 bootstrap system (8.7e6 entries) the input took 0.7 GB; selecting 1230 rows and computing the 322-vector kernel took 37 s.

## Examples

### Basic examples

```python
c = CooMatrix([0, 0, 1], [0, 2, 1], [1, 3, 2], (2, 3))
null_space(c).normal()
```
```text
= [[-3, 0, 1]]
```

```python
linear_solve(c, [1, 4]).normal()
```
```text
= [1, 2, 0]
```

```python
c.to_sparse(max_entries=10).normal()
```
```text
= [[1, 0, 3], [0, 2, 0]]
```

```python
matrix_rank(c, max_bytes=10**6)
```
```text
= 2
```

## Related functions

[`SparseArray`](SparseArray.md) · [`independent_rows`](independent_rows.md) · [`null_space`](null_space.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
