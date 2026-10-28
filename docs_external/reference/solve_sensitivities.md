# solve_sensitivities

> `solve_sensitivities(system, interval, initial, *, parameters=(), initial_state=False, initial_jacobian=None, parameter_jacobian=None, **options)`  
> Integrate a smooth real IVP and first forward parameter/initial-state derivatives.

*Module:* `wolfsymb`

## Details

- The variational equation is S'= f_y S+f_p. parameters selects distinct symbolic keys bound in system.parameters, or labels for a supplied parameter_jacobian(t,y,ctx=). Differentiate the original symbolic RHS before substituting parameter values. initial_jacobian supplies dy0/dparameters, with zero seeds by default; initial_state=True appends identity seeds. Columns are parameters followed by initial state indices, exposed by sensitivity_columns.
- SensitivitySolution is an ODESolution view: calls, derivatives, components and as_numeric_function return the primal state; sensitivities(t,order=0,digits=None) returns an (n,m) NumericArray. order=1 differentiates the dense sensitivity representation. augmented exposes the full ODESolution; counters and segments describe that augmented integration. Partial domains, work limits and precision restrictions remain in force. Automatic restart is rejected because silently resetting derivative seeds changes their meaning.
- Exact symbolic augmentation uses the existing Taylor/closed-polynomial/machine/MP Radau backends. Callback systems require supplied state and parameter derivatives; derivative callbacks must honor ctx. At machine precision the adapter batches tangent products with NumPy; MP products skip represented zero entries. MP finite-precision parameter data cannot be promoted. At most 64 columns and 1024 augmented states are allowed, additionally subject to the selected backend limits.
- All augmented components participate in the existing local error controls. No global derivative accuracy is certified. This first contract is real and smooth: events, breakpoints, resets and event-time derivatives are rejected, along with nonsmooth/nonanalytic symbolic heads. Callers must ensure callback smoothness and valid domains. Higher derivatives, adjoints and differentiation through adaptive solver control flow are not provided.

## Examples

### Basic examples

```python
a=symbol("a"); s=solve_sensitivities(ODESystem([a*u],[u],t,parameters={a:2}),(0,1),[1],parameters=[a],initial_state=True,digits=30); s.sensitivities(1).shape,s.complete
```
```text
= ((1, 2), True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `parameters` |  | `'()'` |  |
| `initial_state` |  | `False` | initial_state=True appends the identity state seed. Events and breakpoints are rejected; tolerances control all augmented states. Callback systems require a supplied state Jacobian. |
| `initial_jacobian` |  | `None` |  |
| `parameter_jacobian` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
