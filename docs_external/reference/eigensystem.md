# eigensystem

> `eigensystem(matrix, b=None, *, digits=15, hermitian=None, k=None, which="LM", sigma=None, tolerance=None, max_iterations=1000, certified=False)`  
> Numerical right eigenpairs and diagnostics for A v = lambda B v.

*Module:* `wolfsymb`

## Details

- Returns SpectrumResult: values, vectors, homogeneous, residuals, converged (per pair), complete, reason, backend, digits, requested, max_iterations, clusters, condition_estimates and eigenvalue_enclosures. Each homogeneous pair has alpha, beta, kind and value. A zero beta marks an infinite eigenvalue; alpha=beta=0 marks an indeterminate pair and fails convergence. values uses None for either case. No inverse of B is formed.
- Vectors are columns with Euclidean norm one and largest component phase-fixed. Machine vectors are a read-only NumPy array; multiprecision vectors are NumericArray with shape (dimension, returned_pairs). Values are tuples of NumericValue. Script/Mathematica Eigensystem returns {values, vectors_as_rows}; infinite eigenvalues become oo. Ordering is backend-dependent, not Mathematica absolute-value order.
- Machine auto dispatch checks exact array Hermiticity; it never silently symmetrizes. Hermitian-definite generalized problems use Cholesky and LAPACK; indefinite/singular pencils use the general homogeneous solver. hermitian=True requires positive-definite B. Generalized and sparse requests above 15 digits are rejected.
- Exact dense inputs at higher precision use FLINT/Arb QR, with simple-spectrum validation for general matrices. Hermitian clusters are reorthogonalized and checked; mpmath is the fallback. certified=True requires exact dense input and an Arb-validated simple spectrum. certified refers to eigenvalue_enclosures only: normalized point eigenvectors are not certified. Printed decimal rounding is included in enclosure radii. Repeated-spectrum certification is currently rejected.
- Sparse standard spectra require 0<k<n-1 and machine precision. which selects LM/SM/LA/SA/BE for real symmetric matrices and LM/SM/LR/SR/LI/SI for general or complex matrices. sigma enables shift-invert; factorization cost is included. ARPACK nonconvergence returns the converged subset with complete=False, without dense fallback. Dense k requests also use ARPACK. Generalized sparse pencils and LinearOperator inputs are unsupported.
- Residuals use the Frobenius matrix norm and Euclidean vector norm: ||beta A v-alpha B v|| / ((|beta| ||A||+|alpha| ||B||)||v||); identity B uses its operator norm 1. Common scaling avoids overflow. Serialized homogeneous coordinates and multiprecision vectors are rechecked. Default tolerance is 10^(-digits+2); machine acceptance is floored at 50 eps. Small residuals do not bound nonnormal eigenvalue errors.
- Ordinary machine general problems report reciprocal left/right overlap estimates; ordinary Hermitian problems report condition 1. Numerical clusters indicate proximity, not exact multiplicity. Unavailable conditioning is None. max_iterations controls ARPACK and each Arb QR precision attempt; LAPACK and mpmath expose no matching iteration limit. iterations remains None. Abort/deadline checks surround foreign calls; they cannot interrupt one running LAPACK/Arb/mpmath operation.
- Precision cannot be promoted beyond the input metadata. NumPy float32 provides 6 digits, float64 15; raw mpmath values need approx(...,digits=...). Exact integers, fractions and closed Expr support higher precision. Exact-only imports do not load NumPy/SciPy; machine functions require them when called.
- Conversion accepts N[Eigensystem[m],p], N[Eigenvectors[m],p], N[Eigenvalues[m],p], explicit machine entries and the dense pencil {A,B}. Positive/negative k select largest/smallest magnitude partial spectra. Exact Eigensystem/Eigenvectors, arbitrary Method options and arbitrary-precision literal provenance are outside the converted subset; use explicit exact input plus N or the Python API.

## Examples

### Basic examples

```python
r=eigensystem(a,digits=50); r.complete,r.backend,r.residuals
```
```text
= (True, 'FLINT Arb simple spectrum', ('2.1579614710641365677221310370949977980564693025370986611654644885517311498960313e-51', '3.3353163359671308833867874705925735979878268798416087532710281007473725632215652e-51', '3.3353163359671308833867874705925404682836232440861735681653561089603946996548862e-51'))
```

```python
r=eigensystem([[1,0],[0,2]],b=[[1,0],[0,0]],hermitian=False,tolerance=1e-12,max_iterations=1000); [p.kind for p in r.homogeneous]
```
```text
= ['finite', 'infinite']
```

```python
r=eigensystem(sp.diags([-np.ones(31),2*np.ones(32),-np.ones(31)],[-1,0,1]),k=3,which="LM",sigma=0); r.complete,r.vectors.shape
```
```text
= (True, (32, 3))
```

```python
r=eigensystem(a,digits=50,certified=True); r.certified,len(r.eigenvalue_enclosures)
```
```text
= (True, 3)
```

```ws
numericEigensystem({{2,1},{1,2}},30)
```
```text
{{1.0, 3.0}, {{0.707106781186547524400844362105, -0.707106781186547524400844362105}, {0.707106781186547524400844362105, 0.707106781186547524400844362105}}}
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `b` |  | `None` | General pencils retain alpha/beta, including infinite and indeterminate pairs. Sparse selection is machine-only, standard (b=None), with 0<k<n-1. Certified requests require exact dense input with a simple spectrum and Arb. |
| `digits` |  | `15` | correct significant digits of numerical results |
| `hermitian` |  | `None` | None detects Hermitian input; True validates the stated structure; False requests general solving. |
| `k` |  | `None` |  |
| `which` |  | `'LM'` |  |
| `sigma` |  | `None` |  |
| `tolerance` |  | `None` |  |
| `max_iterations` |  | `1000` | ARPACK budget and budget per Arb QR precision attempt; not an interruptible wall-time limit. |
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
