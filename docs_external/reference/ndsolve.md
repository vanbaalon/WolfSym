# ndsolve

> `ndsolve(equations, functions, interval, *, initial_conditions=(), parameters=None, **options)`  
> Lower higher-order IVP equations and integrate the resulting state system.

*Module:* `wolfsymb`

## Details

- Python unknowns are applied functions f(t); interval is (t,start,end). Equations/conditions are Equation objects or (lhs,rhs) tuples. Each function has differential order 1..8 and exactly one condition per lower derivative. Conditions may be mixed into the equation list. All initial conditions must be at one endpoint; the upper endpoint selects reverse integration.
- Highest derivatives must enter linearly, one highest derivative isolated per equation. Coupled RHS expressions are supported; coupled derivative mass matrices, DAEs, delays, PDEs and singular initial points are rejected. Missing/duplicate conditions and unbound parameters are errors. The state includes lower derivatives; function_indices maps original function names to state components.
- Python returns ODESolution. Script/converted NDSolve returns {{f -> component,...}}, while NDSolveValue returns one component or a list. y(t)/.first(s) produces a reusable ODEExpression; replace its remaining time symbol or call it to evaluate. Closed combinations and first derivatives of solution functions are supported. General symbolic manipulation of numerical solution objects is outside the subset. The Mathematica bridge exports ODESolutionData display metadata, not a native InterpolatingFunction; reuse and sample the live object inside the WolfSymb session.
- Converted options: integer WorkingPrecision/AccuracyGoal/PrecisionGoal/MaxSteps, MaxStepSize, and documented Method strings. Machine or precision-tagged literals cannot be promoted into arbitrary precision. WhenEvent[g==0,"StopIntegration",Direction->1] is supported. The downloaded RG notebook's Boolean EventLocator/Throw actions produce a diagnostic instead of silently dropping events.

## Examples

### Basic examples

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

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. No infinite Carleman series is truncated.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
