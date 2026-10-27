# numerical_rank

> `numerical_rank(matrix, *, digits=15, tolerance=None, report=False)`  
> Tolerance-dependent rank from singular values, separate from exact matrix_rank.

*Module:* `wolfsymb`

## Details

- Counts singular values strictly greater than an absolute tolerance. Default threshold is max(rows,columns)*10^(-digits)*largest_singular_value. Changing scale or tolerance can change the result. Rectangular dense matrices are supported; sparse SVD is not.
- report=True returns NumericalRankResult with rank, tolerance, singular_values, digits, backend and certified=False. Uses SciPy SVD at machine precision and mpmath SVD above 15 digits. The exact matrix_rank API is unchanged. Converted MatrixRank with explicit machine entries selects this numerical operation; Mathematica Tolerance options are not silently interpreted as this absolute threshold.

## Examples

### Basic examples

```python
numerical_rank([[1,0],[0,Fraction(1,10**20)]])
```
```text
= 1
```

```python
r=numerical_rank([[1,0],[0,Fraction(1,10**20)]],digits=50,tolerance=Fraction(1,10**10),report=True); r.rank,r.tolerance
```
```text
= (1, NumericValue(real='0.0000000001', imag='0.0', digits=50, error=None, certified=False, source='computed'))
```

```ws
numericalRank({{1,0},{0,1/10^20}},15)
```
```text
1
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `tolerance` |  | `None` |  |
| `report` |  | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported matrix, precision, symmetry or backend
- `E_NUMERICAL_PRECISION`: backend validation or returned-point residual failure

## Algorithms and credits

See the [Stage 6 implementation and measured comparisons](../development/physics-stage6-report.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Machine arithmetic calls SciPy/LAPACK and ARPACK; FLINT/Arb supplies native multiprecision QR, simple-spectrum validation and matrix exponentials. mpmath supplies portable fallbacks.

## Related functions

[`eigensystem`](eigensystem.md) · [`eigenvalues`](eigenvalues.md) · [`eigenvectors`](eigenvectors.md) · [`numerical_matrix_exp`](numerical_matrix_exp.md) · [`numerical_rank`](numerical_rank.md) · [`matrix_rank`](matrix_rank.md)

## Guides

[Numerical spectra and matrix functions](guide-numeric-spectra.md)
