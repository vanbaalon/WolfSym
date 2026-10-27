# ODEEvent

> `ODEEvent(function, terminal=False, direction=0, name="event", detection="auto")`  
> Continuous real scalar zero event for an ODE solution.

*Module:* `wolfsymb`

## Details

- function is a symbolic expression in system.time/states, or a callback f(t,y[,ctx=...]). terminal=True stops at the localized root. direction is -1, 0 or +1 and follows integration order, including backward integration. name labels recorded occurrences.
- detection="auto" isolates supported symbolic polynomial events within each step. Time-only polynomials work with all backends and cache their roots per solve. State-dependent polynomials require Taylor dense output; only referenced real state coefficients are prepared. Unsupported expressions, callbacks, other dense backends or exceeded preparation/isolation budgets fall back to endpoint signs with explicit diagnostics.
- detection="sign" retains endpoint-sign detection, which may miss multiple crossings and grazing roots. detection="polynomial" requires the polynomial path and raises UnsupportedDomainError when it is unavailable. Nonnegative integer powers through 64, degree at most 96 after stripping an outer positive power, 256 nodes/1024 edges, 32768 coefficient bits and 512 subdivision nodes bound the path. General high-degree repeated-root clusters can remain unresolved.
- A zero at the initial point is recorded regardless of direction, including immediate terminal stopping. Later grazing roots are reported only for direction=0. Roots are processed in integration order, stopping at the first terminal occurrence. Identically zero polynomials have no discrete later roots. Boolean predicates are rejected. Exact shared-step roots are deduplicated; resets and discontinuity cooldown are not implemented.
- EventOccurrence adds detection (initial, sign, polynomial-time or polynomial-dense), multiplicity and polynomial_interval. The last field contains exact Fraction endpoints isolating a root of the frozen event polynomial; it does not bound the error of the numerical ODE trajectory. Real nonrational constants and dense coefficients are frozen at guarded precision. The public time/state remain approximate NumericValues; certified=False.
- solution.event_detection contains polynomial_steps, sign_steps, identically_zero_steps and fallback_reasons per event. Interior-start solutions sum branch counters and retain branch details. Limits are checked per event/step and do not replace the RHS max_evaluations budget.
- Only StopIntegration actions are converted from WhenEvent. Arbitrary actions, Boolean EventLocator conditions, state resets and notebook side effects are unsupported. Restart explicitly from a completed solution, optionally with a new state.

## Examples

### Basic examples

```python
s=solve_ivp(ODESystem([1],[u],t),(0,1),[0],digits=30,method="Taylor",events=[ODEEvent((u-Fraction(1,4))*(u-Fraction(3,4)),detection="polynomial")]); [float(e.time) for e in s.events]
```
```text
= [0.25, 0.75]
```

```python
e=ODEEvent(u-Fraction(1,3),terminal=True,direction=1,name="threshold"); s=solve_ivp(ODESystem([1],[u],t),(0,1),[0],events=[e]); s.reason,float(s.events[0].time)
```
```text
= ('terminal_event', 0.333333333333333)
```

```ws
s := ndsolveValue({diff[t](y(t)) = 1, y(0) = 0, odeEvent(y(t)-1/3,1)}, y, {t,0,1})
s(1/4)
```
```text
0.25
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `terminal` | bool | `False` |  |
| `direction` | int | `0` |  |
| `name` | str | `'event'` | the display name of the result |
| `detection` | str | `'auto'` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
