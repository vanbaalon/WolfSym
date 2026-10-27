# classify_extremum

> `classify_extremum(objective, variables, point, *, constraints=(), bounds=None, digits=15, variable_scale=None, constraint_scale=None, tol=None, curvature_tol=None)`  
> Check scaled stationarity, feasibility and constrained Lagrangian curvature.

*Module:* `wolfsymb`

## Details

- Independent numerical evaluation of analytic derivatives. Multipliers minimize the stationarity residual with nonnegative inequality multipliers. The Lagrangian is f-sum(lambda_i*c_i), with c_i>=0; equalities have free multipliers. Multipliers use scaled variables/constraints, and active_constraints identifies their order.
- With independent active normals and strict complementarity, eigenvalues are computed on the feasible tangent nullspace. Nonlinear constraint Hessians enter the Lagrangian. Weakly active inequalities are unresolved_critical_cone, even if nulling all active normals would erase a negative feasible direction.
- Other labels: strict_local_minimum, saddle, negative_tangent_curvature, nonstationary, infeasible, unresolved_zero_modes, unresolved_constraint_rank. All are approximate numerical evidence. Re-evaluate near-flat spectra at increasing precision and physically appropriate variable scales.

## Examples

### Basic examples

```python
classify_extremum(x*x-y*y,[x,y],[0,0]).classification
```
```text
= saddle
```

```python
classify_extremum(y,[x,y],[0,0],constraints=[eq(y,x*x)]).classification
```
```text
= strict_local_minimum
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `constraints` |  | `'()'` |  |
| `bounds` |  | `None` |  |
| `digits` |  | `15` | correct significant digits of numerical results |
| `variable_scale` |  | `None` |  |
| `constraint_scale` |  | `None` |  |
| `tol` |  | `None` |  |
| `curvature_tol` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)
