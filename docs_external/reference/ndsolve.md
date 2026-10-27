# ndsolve

> `ndsolve(equations, functions, interval, *, initial_conditions=(), parameters=None, **options)`  
> Lower higher-order IVP equations and integrate the resulting state system.

*Module:* `wolfsymb`

## Details

- Python outputs are applied functions f(t) or derivatives at t; interval is (t,lo,hi) with lo < hi. Each differential unknown has order 1..8 and exactly one condition per lower derivative. All conditions share one point in the closed interval. Endpoint starts preserve forward/reverse behavior; an interior start integrates independently to both endpoints.
- Interior solutions expose branches["left"] and branches["right"], initial_time and sorted actual domain. Events and termination reasons remain on each branch; the combined events are sorted by time and preserve both initial-root records. Event direction follows integration order separately on each branch. Work limits apply per branch; combined counters are sums. Breakpoints are partitioned at the initial point. restart requires branch="left" or "right".
- Highest derivatives may form a nonsingular linear mass matrix of at most 16 functions. Row-equilibrated partial-pivot LU checks scaled conditioning and the original residual at RHS evaluations. Unit/permutation systems retain the direct symbolic path. Singularity at the initial point raises; a later detected mass failure returns an incomplete solution on its accepted domain. General DAEs, nonlinear highest derivatives, delays and PDEs are unsupported. Sampled checks cannot certify nonsingularity between evaluations.
- Explicit acyclic definitions such as V(t)=f(t)^2 are algebraic outputs, not differential states. They may use time, bound parameters, unknown functions and stored lower derivatives; implicit constraints, algebraic cycles and highest derivatives in these definitions are rejected. Their first derivatives use the chain rule and the dense state derivative.
- Python returns ODESolution. Calling it retains the full first-order state vector; function_indices maps base names to that vector. outputs is a tuple of scalar components in requested order, including derivative aliases and algebraic outputs. function_components maps names to base/observable components. Stored derivative states are selected directly; the highest available derivative uses the dense derivative of the last state. No extrapolation or precision promotion is allowed.
- Script/converted NDSolve returns rule lists; NDSolveValue returns scalar components in requested order. Derivative rules are distinguished from base-function rules. y(t)/.first(s) produces a reusable ODEExpression. Substitute its remaining time symbol or call it to evaluate. The bridge exports ODESolutionData or ODEOutputData display metadata, not native InterpolatingFunction objects. General symbolic manipulation of numerical solutions remains outside the subset.
- Converted options: integer WorkingPrecision/AccuracyGoal/PrecisionGoal/MaxSteps, MaxStepSize, and documented Method strings. Machine or precision-tagged literals cannot be promoted into arbitrary precision. WhenEvent[g==0,"StopIntegration",Direction->1] is supported. The downloaded RG notebook's Boolean EventLocator/Throw actions produce a diagnostic instead of silently dropping events.

## Examples

### Basic examples

```python
s=ndsolve([(diff(f(t),t),-f(t)),(f(0),1)],[f(t),diff(f(t),t)],(t,-1,1),digits=30); len(s.outputs),s.complete
```
```text
= (2, True)
```

```python
g=function("g",1); s=ndsolve([(diff(f(t),t),-f(t)),(g(t),f(t)**2),(f(0),1)],[f(t),g(t)],(t,-1,1)); float(s.outputs[1](0))
```
```text
= 1.0
```

```python
s=ndsolve([(diff(f(t),t,2),-f(t)),(f(0),1),(substitute(diff(f(t),t),{t:0}),0)],f(t),(t,0,1),digits=30); s.complete
```
```text
= True
```

```python
s=ndsolve([(diff(f(t),t),-a*f(t))],f(t),(t,0,1),initial_conditions=[(f(0),1)],parameters={a:2}); s.complete
```
```text
= True
```

```ws
s := ndsolve({diff[t](y(t)) = -y(t), y(0) = 1}, y, {t,0,1})
y(1) /. first(s)
```
```text
0.367879441171442
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `initial_conditions` |  | `'()'` |  |
| `parameters` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
