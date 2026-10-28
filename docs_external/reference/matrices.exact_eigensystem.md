# matrices.exact_eigensystem

> `matrices.exact_eigensystem(matrix)`  
> exact eigenvalues and eigenvectors as Mathematica's `Eigensystem`.
>
> `matrices.exact_eigenvectors(matrix)`  
> the eigenvectors alone (a list of vectors).

*Module:* `wolfsymb`

## Details

- Returns (values, vectors): each eigenvalue repeated by its algebraic multiplicity, with a basis of its eigenspace (Mathematica's NullSpace normalization: the free coordinate is 1, the free columns in decreasing order, rational vectors cleared of denominators) and zero vectors where the geometric multiplicity is smaller (defective matrices). Numeric eigenvalues are ordered as Mathematica's: decreasing absolute value, ties by increasing real part, then decreasing imaginary part.
- Rational matrices: per irreducible factor m of the characteristic polynomial the nullspace of A - z I is computed once over K = Q[z]/(m) (exact, no zero tests); its conjugates are substituted, so values and vectors are rationals, radicals (degree 2) or single `root` objects (degree >= 3, entries root-reduced as Mathematica writes them). Matrices with parameters or Gaussian entries need linear and quadratic characteristic factors (the kernel's zero test decides the echelon form).
- `eigenvectors(matrix)` without digits returns the same vectors as columns (Python convention); the script functions `eigenvectors`, `eigensystem` return rows, as Mathematica. Agreement with Mathematica 15 on a 26-matrix corpus: tests/differential/eigen.

## Examples

### Basic examples

```python
matrices.exact_eigensystem([[2,1],[1,2]])
```
```text
= ([3, 1], [[1, 1], [-1, 1]])
```

```python
matrices.exact_eigensystem([[1,1],[0,1]])
```
```text
= ([1, 1], [[1, 0], [0, 0]])
```

```python
matrices.exact_eigenvectors([[0,0,1],[1,0,0],[0,1,1]])
```
```text
= [[root(x^3 + x - 1, 1), root(x^3 + 2*x^2 + x - 1, 1), 1], [root(x^3 + x - 1, 2), root(x^3 + 2*x^2 + x - 1, 3), 1], [root(x^3 + x - 1, 3), root(x^3 + 2*x^2 + x - 1, 2), 1]]
```

```python
matrices.exact_eigensystem([[a,b],[b,a]])
```
```text
= ([a - b, a + b], [[-1, 1], [1, 1]])
```

```ws
eigensystem({{1,2},{3,4}})
```
```text
{{sqrt(33) / 2 + 5/2, 5/2 - sqrt(33) / 2}, {{sqrt(33) / 6 - 1/2, 1}, {-sqrt(33) / 6 - 1/2, 1}}}
```

## Algorithms and credits

Eigenspaces over the number field of each characteristic factor, never a splitting field (as linsys.jordan_form: M. Giesbrecht, Nearly optimal algorithms for canonical matrix forms, SIAM J. Comput. 24 (1995)); characteristic polynomials factored with FLINT; algebraic numbers by FLINT qqbar.

## Related functions

[`eigenvectors`](eigenvectors.md) · [`null_space`](null_space.md) · [`jordan_form`](jordan_form.md)

## Guides

[Exact matrices and sparse coefficient systems](guide-exact-matrices.md)
