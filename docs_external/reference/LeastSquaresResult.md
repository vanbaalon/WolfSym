# LeastSquaresResult

> `LeastSquaresResult`  
> Local residual candidate and Jacobian diagnostics.

*Module:* `wolfsymb`

## Details

- point, variables, rules, residuals, residual_norm, rank, singular_values, condition_number, converged, reason, evaluations, derivative_method, method, working_digits and optimality are reported. optimality is the checked projected-gradient infinity norm. certified=False and global_certified=False.

## Examples

### Basic examples

```python
r=least_squares(a-1,a,0); r.converged,r.global_certified
```
```text
= (True, False)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `certified` | bool | `False` |  |
| `global_certified` | bool | `False` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported precision, model or source-data precision

## Algorithms and credits

Uses existing SciPy LAPACK GELSD and trust-region reflective least_squares, and mpmath SVD. See [R2 implementation, measurements and limitations](../development/physics-round2-r2-observables.md) and [authors/software credits](../development/numerical-methods-credits.md). No normal equations, source-code port or new dependency.

## Related functions

[`find_fit`](find_fit.md) · [`least_squares`](least_squares.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`find_maximum`](find_maximum.md)

## Guides

[Numerical fitting and least squares](guide-numeric-fitting.md)
