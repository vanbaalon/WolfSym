# eigenvalues

> `eigenvalues(matrix, b=None, *, digits=None, **options)`  
> Exact ordinary values, or explicit numerical values; generalized results preserve alpha/beta.

*Module:* `wolfsymb`

## Details

- Without digits/options, exact ordinary matrices retain the existing symbolic characteristic-factor route. Numerical requests use eigensystem; incomplete results raise E_NUMERICAL_PRECISION. Use eigensystem itself to inspect partial convergence.
- Ordinary numerical output is a tuple of NumericValue. Generalized output is a tuple of HomogeneousEigenvalue, including infinite values. Numerical options are forwarded to eigensystem. No numerical ordering guarantee is made.

## Examples

### Basic examples

```python
eigenvalues([[2,1],[1,2]])
```
```text
= [3, 1]
```

```python
eigenvalues(a,digits=50)
```
```text
= (NumericValue(real='1.2599210498948731647672106072782283505702514647015', imag='0.0', digits=50, error=None, certified=False, source='computed'), NumericValue(real='-0.62996052494743658238360530363911417528512573235075', imag='-1.0911236359717214035600726141898088813258733387403', digits=50, error=None, certified=False, source='computed'), NumericValue(real='-0.62996052494743658238360530363911417528512573235075', imag='1.0911236359717214035600726141898088813258733387403', digits=50, error=None, certified=False, source='computed'))
```

```python
[p.kind for p in eigenvalues([[1,0],[0,2]],b=[[1,0],[0,0]],digits=15)]
```
```text
= ['finite', 'infinite']
```

```ws
eigenvalues({{2,1},{1,2}})
numericEigenvalues({{0,0,2},{1,0,0},{0,1,0}},30)
```
```text
{3, 1}
{1.25992104989487316476721060728, (-0.629960524947436582383605303639+-1.09112363597172140356007261419*I), (-0.629960524947436582383605303639+1.09112363597172140356007261419*I)}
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
