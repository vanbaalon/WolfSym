# StabilityResult

> `StabilityResult`  
> Separate numerical feasibility, KKT and tangent curvature evidence.

*Module:* `wolfsymb`

## Details

- Fields: classification, stationarity, constraint_violation, scaled_violation, tangent_eigenvalues, multipliers, active_constraints, constraint_rank, working_digits, certified=False, derivative_method, curvature_method, derivative_error and curvature_error (entrywise estimates, not bounds). Working precision is not an error bound.

## Examples

### Basic examples

```python
classify_extremum(x**4,x,0).classification
```
```text
= unresolved_zero_modes
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `certified` | bool | `False` |  |
| `derivative_method` | str | `'symbolic'` |  |
| `curvature_method` | str | `'symbolic'` |  |
| `derivative_error` | object | `None` |  |
| `curvature_error` | object | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)
