# solve_bvp

> `solve_bvp(rhs, boundary, mesh, guess, *, parameters=None, rhs_jacobian=None, boundary_jacobian=None, tolerance=1e-6, boundary_tolerance=None, max_nodes=1000, max_calls=10000, digits=15, branch_label=None)`  
> Solve a real machine two-point BVP by residual-controlled collocation.

*Module:* `wolfsymb`

## Details

- rhs(x,y[,p]) returns shape (n,m), boundary(ya,yb[,p]) returns (n+k,), with n states, m nodes, and k unknown constant parameters. Parameters are located from their initial guesses; no mode or branch completeness is claimed.
- Jacobians are optional. RHS derivatives have shapes (n,n,m), and (n,k,m) when parameters are present. Boundary derivatives have shapes (n+k,n), (n+k,n), and optionally (n+k,k). Missing derivatives use finite differences. All callback arrays are copied to protect solver state.
- Convergence requires backend success, boundary residual <= boundary_tolerance, backend RMS residual <= tolerance, and independent sampled scaled pointwise defect <= 5*tolerance. These are numerical diagnostics, not enclosures or solution error certificates.
- Only real float64/integer data and digits=15 are supported. Mesh must be strictly increasing; guess is state-by-node. No singular term, complex/MP solve, event handling, continuation or adaptive-iteration callback is exposed.
- max_calls bounds callback batches, max_nodes bounds adaptation, and conservative state/Jacobian array-size caps apply. These are not process-memory or wall-clock limits. Explicit abort_scope requests are checked between callbacks; time_limit does not impose a deadline on this Python/SciPy solve.
- A failed result may retain an approximate candidate. Ordinary evaluation refuses it; sample(...,allow_unconverged=True) is explicitly diagnostic. A callback-limit interruption can return no candidate. Callback exceptions propagate.

## Examples

### Basic examples

```python
sol.converged, round(float(sol(0.5).values[0]), 12)
```
```text
= (True, 0.125)
```

```python
sol.sample([0.,0.5,1.]).shape
```
```text
= (2, 3)
```

### Possible issues

```python
sol.certified, sol.working_digits
```
```text
= (False, 15)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `parameters` |  | `None` | Initial vector of unknown constant parameters; None means no unknown parameters. |
| `rhs_jacobian` |  | `None` | Optional batched state and parameter derivative callback. |
| `boundary_jacobian` |  | `None` | Optional endpoint and parameter derivative callback. |
| `tolerance` |  | `1e-06` | Scaled residual tolerance, finite and at least 1e-12; not a global error bound. |
| `boundary_tolerance` |  | `None` | Absolute residual tolerance for the supplied boundary equations; defaults to tolerance. |
| `max_nodes` |  | `1000` | Maximum mesh nodes, up to 100000, further restricted by the array-size budget. |
| `max_calls` |  | `10000` | Maximum combined RHS/boundary/Jacobian callback batches including the final audit. |
| `digits` |  | `15` | Only 15 is supported by this real machine backend. |
| `branch_label` |  | `None` | Optional user label, at most 128 characters. It does not establish branch identity. |

## Returns

BVPSolution with convergence status, parameter estimates, residual diagnostics, work counts and guarded dense evaluation.

## Algorithms and credits

Uses the installed SciPy fourth-order solve_bvp collocation solver and cubic spline, with validation, limits and independent sampled residual checks added here. See [SciPy documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html), Kierzenka–Shampine (2001), Shampine–Muir–Xu (2006), and Ascher–Mattheij–Russell (1995). No upstream source is copied. [N4a report](../development/physics-n4a-collocation.md).

## Related functions

[`BVPSolution`](BVPSolution.md) · [`shooting_solve`](shooting_solve.md) · [`solve_ivp`](solve_ivp.md)

## Guides

[Boundary-value collocation](guide-numeric-bvp.md)
