# FitResult

> `FitResult`  
> Fitted coefficients and explicit numerical diagnostics.

*Module:* `wolfsymb`

## Details

- point, parameters, rules, residuals, residual_norm, weighted_residual_norm, rank, condition_number, singular_values, converged, reason, method, derivative_method and working_digits describe the solve. identifiable checks full column rank. error_info retains source_error, model_error=None, statistical_model=None and certified=False. confidence_intervals=None. predict(x) and calling the report evaluate the model.

## Examples

### Basic examples

```python
r=find_fit([(0,1),(1,2)],a+b*x,[a,b],x); float(r(Fraction(1,2))),r.confidence_intervals
```
```text
= (1.5, None)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `confidence_intervals` | object | `None` |  |
| `certified` | bool | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported precision, model or source-data precision

## Algorithms and credits

Uses existing SciPy LAPACK GELSD and trust-region reflective least_squares, and mpmath SVD. See [R2 implementation, measurements and limitations](../development/physics-round2-r2-observables.md) and [authors/software credits](../development/numerical-methods-credits.md). No normal equations, source-code port or new dependency.

## Related functions

[`find_fit`](find_fit.md) · [`least_squares`](least_squares.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`find_maximum`](find_maximum.md)

## Guides

[Numerical fitting and least squares](guide-numeric-fitting.md)
