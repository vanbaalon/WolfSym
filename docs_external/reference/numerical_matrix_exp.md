# numerical_matrix_exp

> `numerical_matrix_exp(matrix, *, digits=15, certified=False)`  
> Numerical matrix exponential, including defective matrices.

*Module:* `wolfsymb`

## Details

- This explicit numerical API uses scaling/squaring, independent of eigendecomposition. The separate core matrix_exp API stays exact; script matrixExp retains exact dispatch for exact input without digits. Machine output is a NumPy array; higher precision returns NumericArray. Sparse matrix exponential/action is not implemented.
- Machine arithmetic uses SciPy expm; exact higher-precision input uses native Arb with adaptive precision. Approximate high-precision input uses mpmath. certified=True requires exact input and returns rows of Arb Balls, including printed-midpoint rounding in their radii. Machine overflow and insufficient precision fail explicitly.

## Examples

### Basic examples

```python
numerical_matrix_exp([[0,1],[0,0]]).tolist()
```
```text
= [[1.0, 1.0], [0.0, 1.0]]
```

```python
numerical_matrix_exp([[1,1],[0,1]],digits=50).shape
```
```text
= (2, 2)
```

```python
numerical_matrix_exp([[1,1],[0,1]],digits=50,certified=True)[0][1].certified
```
```text
= True
```

```ws
numericMatrixExp({{1,1},{0,1}},30)
```
```text
{{2.71828182845904523536028747135, 2.71828182845904523536028747135}, {0, 2.71828182845904523536028747135}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `certified` |  | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported matrix, precision, symmetry or backend
- `E_NUMERICAL_PRECISION`: backend validation or returned-point residual failure

## Algorithms and credits

See the [Stage 6 implementation and measured comparisons](../development/physics-stage6-report.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Machine arithmetic calls SciPy/LAPACK and ARPACK; FLINT/Arb supplies native multiprecision QR, simple-spectrum validation and matrix exponentials. mpmath supplies portable fallbacks.

## Related functions

[`eigensystem`](eigensystem.md) · [`eigenvalues`](eigenvalues.md) · [`eigenvectors`](eigenvectors.md) · [`numerical_matrix_exp`](numerical_matrix_exp.md) · [`numerical_rank`](numerical_rank.md) · [`matrix_rank`](matrix_rank.md)

## Guides

[Numerical spectra and matrix functions](guide-numeric-spectra.md)
