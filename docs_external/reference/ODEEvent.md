# ODEEvent

> `ODEEvent(function, terminal=False, direction=0, name="event")`  
> Continuous real scalar zero event for an ODE solution.

*Module:* `wolfsymb`

## Details

- function is a symbolic expression in system.time/states, or a callback f(t,y[,ctx=...]). terminal=True stops at the localized root. direction is -1, 0 or +1 and follows integration order, including backward integration. name labels recorded occurrences.
- A zero at the initial point is recorded, including immediate terminal stopping. Later roots require an endpoint sign change; tangencies, multiple crossings within one accepted step and discontinuous predicates can be missed. Use max_step to impose a sampling scale. Boolean predicates are rejected. Breakpoint event roots are deduplicated.
- Only StopIntegration actions are converted from WhenEvent. Arbitrary actions, Boolean EventLocator conditions, state resets and notebook side effects are unsupported. Restart explicitly from a completed solution, optionally with a new state.

## Examples

### Basic examples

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

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
