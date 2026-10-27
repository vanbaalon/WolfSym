# NumericOptions

> `NumericOptions(digits=15, atol=None, rtol=None, residual_atol=None, residual_rtol=0, max_iterations=100, max_evaluations=2000)`  
> Separate arithmetic precision, stopping tests and work budgets.

*Module:* `wolfsymb`

## Details

- digits is 2..10000. Native scalar programs use FLINT nfloat with 20 guard digits (up to 1200 digits); portable paths use machine arithmetic at <=15 digits and mpmath with 20 guard digits above 15. Guard digits do not promote source precision.
- Defaults for atol, rtol and residual_atol are 10^(-max(1,digits-3)). Residual threshold is residual_atol + residual_rtol * initial_residual_norm (max endpoint residual for brackets). Step threshold is atol + rtol * current_point_norm; norms are infinity norms.
- Both a residual test and a step/bracket-width test are required, except an exactly zero evaluated bracket endpoint/interior residual. A zero floating residual is still not a certified root.
- The evaluation budget counts function evaluations, including finite-difference probes. A fused Taylor value/derivative pass counts as one function evaluation. Separate analytic Jacobian evaluations are additional work; max_iterations bounds the nonlinear loop. A callback's own running time is not bounded by these counters. Existing time_limit and abort_scope are checked cooperatively between callback invocations.
- Pass options=NumericOptions(...) to find_root to replace its scalar option keywords.

## Examples

### Basic examples

```python
NumericOptions(digits=50,atol="1e-45",rtol="1e-45",residual_atol="1e-45",residual_rtol=0,max_iterations=40,max_evaluations=500)
```
```text
= NumericOptions(digits=50, atol='1e-45', rtol='1e-45', residual_atol='1e-45', residual_rtol=0, max_iterations=40, max_evaluations=500)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `15` | correct significant digits of numerical results |
| `atol` | object | `None` |  |
| `rtol` | object | `None` |  |
| `residual_atol` | object | `None` |  |
| `residual_rtol` | object | `0` |  |
| `max_iterations` | int | `100` |  |
| `max_evaluations` | int | `2000` |  |

## Errors

- `E_DOMAIN`: unsupported precision/domain/backend or nonconvergent script FindRoot

## Algorithms and credits

See the [Stage 5 contract, backend inventory and measured comparison](../development/physics-stage5-report.md). See also the [native acceleration methods and benchmarks](../development/physics-numerical-acceleration.md) and [algorithm authors and software credits](../development/numerical-methods-credits.md). Optional runtime dependencies: mpmath>=1.3; SciPy for Brent/TOMS 748, sparse LU and mixed-precision acceleration; NumPy for machine systems of dimension >=3. No additional numerical imports happen until use.

## Related functions

[`find_root`](find_root.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`evaluate`](evaluate.md)

## Guides

[Numerical functions, local roots and interpolation](guide-numeric-workflows.md)
