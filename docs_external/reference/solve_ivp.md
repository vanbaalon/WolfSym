# solve_ivp

> `solve_ivp(system, interval, initial, *, digits=15, method="auto", rtol=None, atol=None, max_steps=100000, max_evaluations=1000000, max_step=None, events=(), breakpoints=())`
> Integrate an ODESystem and return reusable dense output with termination metadata.

*Module:* `wolfsymb`

## Details

- ODESolution exposes requested_interval, domain (sorted actual bounds), integration_interval (oriented actual bounds), steps, evaluations, jacobian_evaluations, linear_factorizations, events, complete, reason, backend, working_digits, rtol and atol. Work budgets return complete=False with a usable partial domain. Invalid inputs and singular initial points fail explicitly. Terminal events count as successful termination, with a shortened domain.
- Calling solution(t) returns NumericArray of state values; solution.derivative(t) differentiates the actual dense representation. component(i) selects a zero-based state and provides a scalar NumericFunction through as_numeric_function(). Dense values can be root-solved and integrated by numeric callbacks. No extrapolation or precision promotion is allowed. restart(end,state=None,**options) starts a new solve at the actual endpoint; tolerances/method/event options are supplied afresh.
- auto prefers exact finite polynomial closure and exponential propagation. Otherwise machine precision uses DOP853; choose Radau or BDF for stiff problems outside the closed class. Exact closed stiff nonlinear systems such as u'=-1000u+v^2, v'=-v are handled at high precision by adding v^2 as a state. General stiff multiprecision ODEs are not promised.
- At digits>15, the nonclosed route is adaptive Taylor integration: supported analytic symbolic heads use sequential power-series coefficients on the expression DAG; arbitrary callbacks/other supported expressions use mpmath Taylor differentiation at elevated internal precision. Callbacks must honor ctx at that elevated precision. Finite-precision callbacks/parameters cannot enter that route. Highest-coefficient estimates and three independent dense defects limit steps. Working precision is restricted to 2..200 digits.
- Defaults atol=rtol=10^(-max(3,digits-3)). Tolerances are local controls, not global guarantees; certified=False and accuracy_digits=None. Machine rtol below 100 machine eps is rejected. Taylor/exponential results require independent accuracy checks for a particular problem. Approximate initial data/parameters cannot be padded into more precise input.
- Interior distinct breakpoints force separate solves and one-sided RHS evaluation, in either direction. A solver restart occurs even when the state is continuous. Event direction follows the integration direction. max_steps counts accepted intervals; max_evaluations bounds RHS calls, not DAG arithmetic or time in foreign matrix routines. Cancellation is cooperative between operations; it does not interrupt a running foreign library call.

## Examples

### Basic examples

```python
s=solve_ivp(system,(0,1),[1,0],digits=50); s.complete,s.backend,s(1).shape
```
```text
= (True, 'Exponential', (2,))
```

```python
s=solve_ivp(system,(0,1),[1,0],method="Radau",rtol=Fraction(1,10**8),atol=Fraction(1,10**10),max_steps=5000,max_evaluations=100000,max_step=Fraction(1,4),breakpoints=[Fraction(1,2)]); s.complete
```
```text
= True
```

```python
s=solve_ivp(ODESystem([1],[u],t),(0,1),[0],events=[ODEEvent(u-Fraction(1,3),True)]); s.reason,s.component(0).as_numeric_function()(Fraction(1,4))
```
```text
= ('terminal_event', NumericValue(real='0.25', imag='0', digits=15, error=None, certified=False, source='function evaluation (not certified)'))
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` |  | `15` | correct significant digits of numerical results |
| `method` |  | `'auto'` |  |
| `rtol` |  | `None` |  |
| `atol` |  | `None` |  |
| `max_steps` |  | `100000` |  |
| `max_evaluations` |  | `1000000` |  |
| `max_step` |  | `None` |  |
| `events` |  | `'()'` |  |
| `breakpoints` |  | `'()'` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
