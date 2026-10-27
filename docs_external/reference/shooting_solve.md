# shooting_solve

> `shooting_solve(factory, initial_state, boundary, interval, parameter_guess, *, digits=15, nodes=None, state_guesses=None, max_iterations=30, residual_tolerance=None, max_amplification=1000000, ode_options=None, sensitivity_rhs=None, initial_jacobian=None, boundary_jacobian=None)`  
> Solve boundary and normalization equations with single or multiple shooting.

*Module:* `wolfsymb`

## Details

- factory(parameters,ctx=) returns ODESystem; initial_state(parameters,ctx=) returns the initial vector. boundary(start,end,parameters,ctx=) returns one residual per parameter. Include normalization in this root problem, for example an accumulated norm state with its endpoint fixed to one. Root guesses locate a solution and may be machine values even for a higher working precision.
- Internal nodes plus state_guesses enable multiple shooting: internal states become unknowns and continuity residuals join the boundary residuals. Explicit guesses are required to avoid propagating an unstable full-interval guess. A large measured finite-perturbation flow amplification makes converged=False, reason="ill_conditioned_flow: add shooting nodes". This diagnostic is not a rigorous condition bound.
- Opt-in sensitivity shooting requires all three callbacks: sensitivity_rhs(t,y,parameters,ctx=) returns df/dparameters, initial_jacobian(parameters,ctx=) returns dy0/dparameters, and boundary_jacobian(start,end,parameters,ctx=) returns (dB/dstart,dB/dend,dB/dparameters). The RHS system must supply a state Jacobian or symbolic state derivatives. All arrays have the corresponding state/parameter dimensions. Single and multiple shooting assemble the full boundary/continuity Jacobian by chain rule. Event/breakpoint solves are rejected in this mode. One exact-point residual/Jacobian cache avoids duplicate flow solves; flow_integrations and jacobian_method report work. Flow amplification uses the computed initial-state tangent instead of perturbed trajectories in this mode.
- ShootingResult includes parameters, segments, root_result, converged, reason, boundary_residual, continuity_residual, flow_amplification and working_digits. Calling it samples the piecewise solution. Each flow must reach its endpoint; terminal events/incomplete flows fail shooting explicitly. Only local solutions are claimed. The existing FindRoot and pivoted/refined linear solvers solve the combined system.

## Examples

### Basic examples

```python
factory=lambda p,ctx: ODESystem([u],[u],t)
initial=lambda p,ctx: [p[0]]
boundary=lambda a,b,p,ctx: [b[0]-1]
r=shooting_solve(factory,initial,boundary,(0,1),[Fraction(1,3)],digits=30,nodes=[Fraction(1,2)],state_guesses=[[Fraction(3,5)]],max_iterations=20,residual_tolerance=Fraction(1,10**20),max_amplification=100,ode_options={"method":"Exponential"}); r.converged
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `nodes` |  | `None` |  |
| `state_guesses` |  | `None` |  |
| `max_iterations` |  | `30` |  |
| `residual_tolerance` |  | `None` |  |
| `max_amplification` |  | `1000000` |  |
| `ode_options` |  | `None` |  |
| `sensitivity_rhs` |  | `None` |  |
| `initial_jacobian` |  | `None` |  |
| `boundary_jacobian` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
