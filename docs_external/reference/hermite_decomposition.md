# hermite_decomposition

> `U, H = hermite_decomposition(A)`  
> the Hermite normal form H of an integer matrix and a unimodular U with U.A = H (Mathematica's HermiteDecomposition).

*Module:* `wolfsymb`

## Details

- A: a list of rows, SparseArray, PackedMatrix or CooMatrix of exact integers, up to 20000 rows and columns (8000 rows with U).
- H is unique: its nonzero rows come first, each pivot is positive and the entries above a pivot lie in [0, pivot). It is FLINT's fmpz_mat_hnf (Pernet-Stein for large inputs, the practical state of the art; Birmpilis-Labahn-Storjohann's cubic algorithm is asymptotically better for square nonsingular input but has no public implementation).
- U comes from FLINT's transform of A restricted to H's pivot columns: those columns have full column rank and A = A_C Y over Q, so U A_C = H[:, C] gives U A = H. FLINT's transform of the whole matrix takes minutes on rank-deficient input (270 s for 390 x 80 of rank 60); this route takes 0.2-0.3 s. U.A = H is checked modulo two primes.
- U is not unique and can differ from Mathematica's (identical in 23 of 53 test matrices; H identical in all). Its entries can be about twice as long as Mathematica's (800 against 300-400 bits on 390 x 80).

## Examples

### Basic examples

```python
U, H = hermite_decomposition([[2, 4, 4], [-6, 6, 12], [10, -4, -16]])
U, H
```
```text
= ([[1, 0, 0], [-1, 3, 2], [3, -4, -3]], [[2, 4, 4], [0, 6, 0], [0, 0, 12]])
```

```python
U, H = hermite_decomposition([[1, 2], [3, 4], [5, 6]])
matrix_dot(U, [[1, 2], [3, 4], [5, 6]]) == H
```
```text
= True
```

## Related functions

[`hermite_normal_form`](hermite_normal_form.md) · [`lattice_reduce`](lattice_reduce.md) · [`matrix_inverse`](matrix_inverse.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
