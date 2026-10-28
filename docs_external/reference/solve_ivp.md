# solve_ivp

> `solve_ivp(system, interval, initial, *, digits=15, method="auto", rtol=None, atol=None, max_steps=100000, max_evaluations=1000000, max_step=None, events=(), breakpoints=(), radau_stages=None)`  
> Integrate an ODESystem and return reusable dense output with termination metadata.

*Module:* `wolfsymb`

## Details

- ODESolution exposes requested_interval, domain (sorted actual bounds), integration_interval (oriented actual bounds), steps, evaluations, jacobian_evaluations, linear_factorizations, events, complete, reason, backend, working_digits, rtol and atol. Work budgets return complete=False with a usable partial domain. Invalid inputs and singular initial points fail explicitly. Terminal events count as successful termination, with a shortened domain.
- Calling solution(t) returns NumericArray of state values; solution.derivative(t) differentiates the actual dense representation. component(i) selects a zero-based state and provides a scalar NumericFunction through as_numeric_function(). Dense values can be root-solved and integrated by numeric callbacks. No extrapolation or precision promotion is allowed. restart(end,state=None,**options) starts a new solve at the actual endpoint; tolerances/method/event options are supplied afresh.
- auto prefers exact finite polynomial closure and exponential propagation. Otherwise machine precision uses DOP853; choose Radau or BDF for stiff problems outside the closed class. Exact closed stiff nonlinear systems such as u'=-1000u+v^2, v'=-v are handled at high precision by adding v^2 as a state. At digits>15, explicit method="Radau" selects a bounded real multiprecision implicit backend. Automatic selection is unchanged.
- At digits>15, the automatic nonclosed route is adaptive Taylor integration: supported analytic symbolic heads use sequential power-series coefficients on the expression DAG; arbitrary callbacks/other supported expressions use mpmath Taylor differentiation at elevated internal precision. Callbacks must honor ctx at that elevated precision. Finite-precision callbacks/parameters cannot enter that route. Highest-coefficient estimates and three independent dense defects limit steps. Working precision is restricted to 2..200 digits.
- Repeated MP polynomial dense queries can use FLINT nfloat with exact internal dyadic transport on rebuilt CPython 3.13+ little-endian 64-bit extensions. Preparation starts on the eighth query per value/derivative order; the native degree cap is 512, internal context cap 1195 digits, with bounded allocation and mpmath fallback. Public precision, original coefficients, domains and approximate NumericArray results are unchanged. Older extensions retain decimal transfer. See the [N5a report and credits](../development/physics-n5a-dyadic-dense.md); this is a transport optimization, not a certified error bound.
- Real polynomial/rational Taylor graphs with multiplication convolutions or reciprocals can use a prepared native coefficient kernel on supported rebuilt extensions. It extends trial orders without recomputing earlier coefficients, uses extra working bits and checks resource/range/cancellation limits. Affine, complex and unsupported graphs keep the portable recurrence. Failures recompute from the original local state; existing step/defect and precision controls remain. See the [N5b report and credits](../development/physics-n5b-taylor-kernel.md).
- MP Radau requires exact symbolic inputs or an arbitrary-precision callback honoring ctx; symbolic, supplied or central-difference state Jacobians are supported. radau_stages optionally selects an integer from 3 through 41; the default increases with requested precision. Arithmetic uses digits+max(25,stages+12) guard digits. Classical endpoint order is 2*stages-1, dense polynomial degree is stages. Six unscaled full/half-step differences control accepted pairs of dense intervals; this is a sampled local estimate, not a global certificate.
- MP Radau uses frozen-Jacobian Newton, a representative-stage refresh, and stage-dependent Newton when convergence is slow. Exact iteration matrix and precision keys bound the LU cache to four factors; scaled linear residual and stage residual/correction checks precede acceptance. Limits are 12 Newton iterations, 32 retries, 256 rows per coupled dense stage matrix, and one million retained dense coefficients. Diagonal systems avoid the coupled matrix. Complex states, general DAEs and state-polynomial all-roots events are outside this backend. Time-polynomial events remain available; auto state-event detection reports its sign fallback.
- On supported rebuilt extensions, MP Radau stage blocks of 16..256 rows use native C++/FLINT assembly, guarded LU factors, repeated solves and residual checks. Native assembly preserves the portable operation order. Conditioning or arithmetic failures lazily rebuild the portable matrix from the original inputs. Factors retain their matrix in native storage; normal iterations do not assemble or multiply it in Python. See the [N5c report and credits](../development/physics-n5c-radau-native.md).
- On supported rebuilt extensions, MP Radau also prepares native stage buffers for residuals, scales and correction updates, and native dense coefficients/values/first derivatives. Rounded products, sums and Horner operations preserve the portable order; extreme exponent spreads fall back. Dense coefficients are exported lazily for audits or fallback. native_stage_evaluations, native_stage_updates, native_dense_preparations and native_stage_fallbacks report this path. See the [N5d report and credits](../development/physics-n5d-radau-stages.md).
- MP Radau tableaux are reused by stage count and bit precision within the existing thread-local prepared-cache limits (8 MiB and 32 entries shared with other prepared objects). Cached immutable integer tuples create fresh caller-context arrays. Supported rebuilt extensions construct the integrated basis and collocation matrix in guarded native arithmetic and audit moments; failed native preparation uses portable Lagrange construction. Gauss–Jacobi nodes remain mpmath. tableau_backend and tableau_cache_hit report the path. Guarded tableau rounding can differ from the portable builder. See the [N5e report and credits](../development/physics-n5e-radau-tableau.md).
- Supported rebuilt extensions can evaluate bounded real MP Radau RHS and state-Jacobian expression tapes in native arf arithmetic. Ordered sums/products, squares and reciprocals preserve the represented operations. Automatic RHS dispatch requires at least 32 nodes and a square or reciprocal; native Jacobian batching covers 4..256 states and only structurally present state derivatives. Other expressions and callbacks retain portable evaluation. implicit_diagnostics["native_expressions"] reports rhs/jacobian prepared flags, evaluations and runtime fallbacks for symbolic MP Radau solves. See the [N5f report and credits](../development/physics-n5f-native-expressions.md).
- Rebuilt native MP Radau factors can use exact dependency blocks for matrices with at least 32 rows, at least three strongly connected components, no block larger than half the rows and sufficient bounded storage. Other cases retain dense LU. Full original-matrix inverse/conditioning and rounded-correction residual checks remain; the 256-row coupled limit is unchanged. native_block_factorizations, max_native_blocks and max_native_block_size report this path. See the [N5g report and credits](../development/physics-n5g-block-factors.md).
- implicit_diagnostics records stages, arithmetic digits, attempted/rejected steps, Newton failures/iterations, refreshes, factor reuse, residual maxima and retained coefficients. Native diagnostics add native_factorizations, native_linear_solves, native_fallbacks, max_native_condition and max_native_inverse_residual; these are approximate sanity checks, not certificates (None for other backends). Interior-start results retain left/right diagnostics. Work, storage and exhausted Newton retries return a usable partial domain with an explicit reason; unsupported inputs raise. A stage count or working precision is never a promise of achieved accuracy.
- Defaults atol=rtol=10^(-max(3,digits-3)). Tolerances are local controls, not global guarantees; certified=False and accuracy_digits=None. Machine rtol below 100 machine eps is rejected. Taylor/exponential results require independent accuracy checks for a particular problem. Approximate initial data/parameters cannot be padded into more precise input.
- Interior distinct breakpoints force separate solves and one-sided RHS evaluation, in either direction. A solver restart occurs even when the state is continuous. Event direction follows the integration direction. max_steps counts accepted intervals; max_evaluations bounds RHS calls, not DAG arithmetic or time in foreign matrix routines. Cancellation is cooperative between operations; it does not interrupt a running foreign library call.

## Examples

### Basic examples

```python
s=solve_ivp(ODESystem([-1000*u-u*u],[u],t),(0,Fraction(1,100)),[1],digits=30,method="Radau",rtol="1e-20",atol="1e-22"); s.complete,s.backend
```
```text
= (True, 'Radau MP')
```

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
| `radau_stages` |  | `None` | Optional MP Radau stage count (integer 3..41); only valid with method=Radau and digits>15. |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
