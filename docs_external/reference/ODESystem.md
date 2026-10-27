# ODESystem

> `ODESystem(rhs, states=None, time=None, *, parameters=None, dimension=None, precision="machine", jacobian=None)`  
> Prepare y'=f(t,y), from symbolic expressions or a numerical callback.

*Module:* `wolfsymb`

## Details

- Symbolic states/time must be distinct symbols; one RHS per state is required. All other symbols must be bound by parameters. Symbolic differentiation supplies state Jacobians and structural sparsity to implicit real solvers. Approximate parameters retain their precision provenance.
- Callbacks use f(t,y) at machine precision, or f(t,y,ctx=...) with precision="arbitrary". dimension is mandatory for callbacks. A supplied Jacobian is state-only, jacobian(t,y[,ctx=...]). Complex machine systems are always split into real and imaginary coordinates, including nonholomorphic RHS; split systems use real finite differences and a block sparsity pattern.
- Autonomous polynomial systems can be lifted to a finite monomial system only when closure under the Lie derivative is exact, within 48 monomials and degree 8. Otherwise auto falls back to adaptive integration. No polynomial truncation is permitted. The prepared representation is reusable; it caches lowering/closure, never solved trajectories.

## Examples

### Basic examples

```python
ODESystem([-a*u,v-u],states=[u,v],time=t,parameters={a:2}).jacobian_sparsity
```
```text
= ((True, False), (True, True))
```

```python
s=ODESystem(lambda t,y:[-y[0]],dimension=1,precision="machine",jacobian=lambda t,y:[[-1]]); solve_ivp(s,(0,1),[1]).complete
```
```text
= True
```

```python
s=ODESystem(lambda t,y,ctx:[y[0]**2],dimension=1,precision="arbitrary"); solve_ivp(s,(0,Fraction(1,10)),[1],digits=30).complete
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `states` |  | `None` |  |
| `time` |  | `None` |  |
| `parameters` |  | `None` |  |
| `dimension` |  | `None` |  |
| `precision` |  | `'machine'` |  |
| `jacobian` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported ODE, precision, condition, event or query outside actual domain
- `E_NUMERICAL_PRECISION`: failed numerical workflow

## Algorithms and credits

See the [Stage 7 report](../development/physics-stage7-report.md) and [numerical-method credits](../development/numerical-methods-credits.md). Machine adaptive integration calls SciPy DOP853/Radau/BDF. Arbitrary precision uses formal power-series recurrence on the expression DAG, mpmath Taylor fallback, or a verified finite polynomial closure with a matrix exponential. Explicit multiprecision Radau uses original Radau IIA collocation, bounded Newton iterations, mpmath quadrature/LU and dense step-doubling control; see the [D2 report](../development/physics-r3b-adaptive.md) for Butcher/mpmath credits and limits. The [D3 report](../development/physics-d3-sensitivities.md) credits the SUNDIALS/CVODES and Biscani–Izzo/heyoka documentation for forward variational equations, and describes original shooting-chain-rule and implicit inverse adapters. No CVODES/heyoka implementation source is copied. No infinite Carleman series is truncated. The [R1 formulation report](../development/physics-round2-r1-ode-formulations.md) documents checked mass-matrix lowering, branch joins and source-fixture attribution. The [R3a event report](../development/physics-r3-events.md) credits Biscani-Izzo event isolation and Mourrain-Rouillier-Roy Bernstein/de Casteljau isolation; no heyoka source is copied.

## Related functions

[`ODESystem`](ODESystem.md) · [`ODEEvent`](ODEEvent.md) · [`solve_ivp`](solve_ivp.md) · [`ndsolve`](ndsolve.md) · [`shooting_solve`](shooting_solve.md) · [`find_root`](find_root.md) · [`numeric_function`](numeric_function.md)

## Guides

[Numerical ODEs, events and shooting](guide-numeric-odes.md)
