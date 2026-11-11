# QuadratureResult

> `QuadratureResult`  
> Result returned by nintegrate.

*Module:* `wolfsymb`

## Details

- value is NumericValue or NumericArray, or None on early failure. converged/reason describe quadrature; accuracy_met additionally requires all error contributions known and their sum within tolerance. certified is reserved for enclosure-preserving computation.
- quadrature_error, inner_error, source_error, interpolation_error and truncation_error are nonnegative decimal strings or None. total_error is None when any contribution is unknown. Also exposes working_digits, method, evaluations, subintervals, failed_regions and evidence. Returned error estimates are not proofs unless certified=True.

## Examples

### Basic examples

```python
r=nintegrate(NumericFunction(lambda a:a*a),(x,0,1)); r.converged,r.accuracy_met,r.total_error
```
```text
= (True, False, None)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `quadrature_error` | Union | `None` |  |
| `inner_error` | Union | `'0'` |  |
| `source_error` | Union | `None` |  |
| `interpolation_error` | Union | `None` |  |
| `truncation_error` | Union | `'0'` |  |
| `total_error` | Union | `None` |  |
| `accuracy_met` | bool | `False` |  |
| `certified` | bool | `False` |  |
| `evaluations` | Union | `0` |  |
| `subintervals` | Union | `0` |  |
| `failed_regions` | list | `'<factory>'` |  |
| `evidence` | list | `'<factory>'` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported method, singularity, domain or precision promotion
- `E_NUMERICAL_PRECISION`: failed script quadrature

## Algorithms and credits

See the [Stage 8 report](../development/physics-stage8-report.md) and [method credits](../development/numerical-methods-credits.md). Scalar symbolic integration reuses Arb; callbacks use SciPy QUADPACK or mpmath. Rectangular cubature uses SciPy Genz–Malik. Polynomial moments are reduced exactly before numerical evaluation.

## Related functions

[`nintegrate`](nintegrate.md) · [`Contour`](Contour.md) · [`QuadratureResult`](QuadratureResult.md) · [`numericQ`](numericQ.md) · [`integration.integrate_numeric`](integration.integrate_numeric.md) · [`numeric_function`](numeric_function.md) · [`solve_ivp`](solve_ivp.md)

## Guides

[Numerical integration and observables](guide-numeric-quadrature.md)
