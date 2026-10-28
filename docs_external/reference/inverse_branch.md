# inverse_branch

> `inverse_branch(function, interval, *, monotonic, digits=15, min_slope=None, max_iterations=100, max_evaluations=2000)`  
> Prepare a scalar inverse on a declared smooth real monotone branch, with implicit derivatives.

*Module:* `wolfsymb`

## Details

- function is a scalar expression or one-input NumericFunction. Callback functions require a supplied derivative. interval contains increasing finite real input bounds. monotonic must be increasing or decreasing: this is a caller declaration, not an inferred theorem. Thirty-three derivative samples, endpoint range checks and checks at every solved/evaluated point reject detected folds and singularities; they cannot prove uniqueness between samples. Restrict the function to a known smooth monotone branch.
- The returned InverseBranch solves f(x)=target within the fixed interval. Calling branch(target) returns a NumericValue; derivative(target) returns 1/f'(x). domain is the image interval. Targets outside it fail, root-budget failures raise NumericalPrecisionError, and insufficient precision cannot be promoted. min_slope defaults to the secant magnitude times 10^(-max(3,digits//2)); smaller slopes or a contradictory sign raise UnsupportedDomainError.
- The last four roots are cached, with root_solves/cache_hits counters. Repeated value/derivative queries share a root. Source function/data must remain unchanged after preparation. as_numeric_function provides a scalar composition adapter with a supplied derivative and the image domain. certified=False and accuracy_digits=None; source-function error and global branch uniqueness remain unproved.

## Examples

### Basic examples

```python
x=symbol("x"); branch=inverse_branch(x+x**3,(0,2),monotonic="increasing",digits=30); branch(2),branch.derivative(2)
```
```text
= (NumericValue(real='1.0', imag='0.0', digits=30, error=None, certified=False, source='inverse branch root; uniqueness declared, not certified'), NumericValue(real='0.25', imag='0.0', digits=30, error=None, certified=False, source='implicit inverse derivative; source error unproved'))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `min_slope` |  | `None` |  |
| `max_iterations` |  | `100` |  |
| `max_evaluations` |  | `2000` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
