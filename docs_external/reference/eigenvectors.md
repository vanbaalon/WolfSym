# eigenvectors

> `eigenvectors(matrix, b=None, *, digits=None, **options)`  
> Exact eigenvectors of exact input, numerical normalized right eigenvectors otherwise; columns.

*Module:* `wolfsymb`

## Details

- Without digits/options an exact ordinary matrix gives its exact eigenvectors as columns (matrices.exact_eigensystem: Mathematica order and normalization, zero columns for defective eigenvalues); digits (default 15 for approximate input) selects the numerical solver.
- Uses eigensystem and raises for incomplete convergence. Python vectors are columns; script/Mathematica vectors are rows. Repeated Hermitian eigenvalues are checked through invariant subspaces, not arbitrary basis phases. A defective general matrix need not supply an independent eigenbasis; inspect conditioning and residuals with eigensystem.

## Examples

### Basic examples

```python
eigenvectors([[2,1],[1,2]])
```
```text
= [[1, -1], [1, 1]]
```

```python
eigenvectors([[2,1],[1,2]],digits=50).shape
```
```text
= (2, 2)
```

```python
eigenvectors([[2,0],[0,3]],b=[[1,0],[0,2]]).shape
```
```text
= (2, 2)
```

```ws
numericEigenvectors({{2,1},{1,2}},30)
```
```text
{{0.707106781186547524400844362105, -0.707106781186547524400844362105}, {0.707106781186547524400844362105, 0.707106781186547524400844362105}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `b` |  | `None` |  |
| `digits` |  | `None` | correct significant digits of numerical results |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported matrix, precision, symmetry or backend
- `E_NUMERICAL_PRECISION`: backend validation or returned-point residual failure

## Algorithms and credits

See the [Stage 6 implementation and measured comparisons](../development/physics-stage6-report.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Machine arithmetic calls SciPy/LAPACK and ARPACK; FLINT/Arb supplies native multiprecision QR, simple-spectrum validation and matrix exponentials. mpmath supplies portable fallbacks.

## Related functions

[`eigensystem`](eigensystem.md) · [`eigenvalues`](eigenvalues.md) · [`eigenvectors`](eigenvectors.md) · [`numerical_matrix_exp`](numerical_matrix_exp.md) · [`numerical_rank`](numerical_rank.md) · [`matrix_rank`](matrix_rank.md)

## Guides

[Numerical spectra and matrix functions](guide-numeric-spectra.md)
