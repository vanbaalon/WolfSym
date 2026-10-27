# least_squares

> `least_squares(residuals, variables, initial, *, bounds=None, digits=15, max_evaluations=1000, tol=1e-10)`  
> Minimize the squared norm of real residuals locally.

*Module:* `wolfsymb`

## Details

- Accepts symbolic scalar/vector residuals or NumericFunction with matching input dimension and scalar/vector shape. Raw vector callbacks need an explicit NumericFunction shape. Only digits=15, real residuals and positive-width box bounds; function domains are intersected with supplied bounds.
- Symbolic/supplied Jacobians are preferred; otherwise SciPy bounded three-point differences are explicitly labeled estimated. No complex-step assumption is made. Convergence requires backend success and a projected-gradient check. The reported rank is that of the final residual Jacobian, not a proof of a unique nonlinear solution.
- evaluations counts all residual callbacks, including numerical probes and final validation. max_evaluations limits SciPy base evaluations, so this count can exceed it. Nonlinear global minima, robust losses, MP nonlinear solves, statistical covariance and sparse large-problem adapters are not supplied.

## Examples

### Basic examples

```python
r=least_squares([a+b-3,a-b-1],[a,b],[0,0]); r.converged,tuple(float(v) for v in r.point)
```
```text
= (True, (2.0, 1.0))
```

```python
f=NumericFunction(lambda p:[p-1,2*p-2],shape=(2,)); least_squares(f,a,0).derivative_method
```
```text
= bounded 3-point finite difference (estimated)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `bounds` |  | `None` |  |
| `digits` |  | `15` | correct significant digits of numerical results |
| `max_evaluations` |  | `1000` |  |
| `tol` |  | `1e-10` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported precision, model or source-data precision

## Algorithms and credits

Uses existing SciPy LAPACK GELSD and trust-region reflective least_squares, and mpmath SVD. See [R2 implementation, measurements and limitations](../development/physics-round2-r2-observables.md) and [authors/software credits](../development/numerical-methods-credits.md). No normal equations, source-code port or new dependency.

## Related functions

[`find_fit`](find_fit.md) · [`least_squares`](least_squares.md) · [`numeric_function`](numeric_function.md) · [`interpolation`](interpolation.md) · [`find_maximum`](find_maximum.md)

## Guides

[Numerical fitting and least squares](guide-numeric-fitting.md)
