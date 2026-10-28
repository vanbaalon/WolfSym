# find_minimum

> `find_minimum(objective, variables, initial, *, constraints=(), bounds=None, digits=15, variable_scale=None, constraint_scale=None, tol=None, curvature_tol=None, max_iterations=200)`  
> Find a local stationary candidate and independently check feasibility and tangent curvature.

*Module:* `wolfsymb`

## Details

- Real symbolic objectives use symbolic first/second derivatives. NumericFunction, callbacks, interpolants and ODE observables are also accepted. Supplied gradients are preferred; otherwise bounded two-step finite differences estimate them. Callback Hessians difference the gradient and remain explicitly estimated, with discrepancy/skew diagnostics and full tangent spectra. estimated_local_minimum and unresolved_derivatives distinguish these paths. Function domains intersect explicit bounds; source_error_info retains observable metadata. Closed smooth eq/le/ge constraints at machine precision; strict inequalities, disjunctions and unsupported derivative heads fail. Explicit bounds have positive width; initial points must lie in bounds.
- Derivative layouts, numerical constants and evaluator programs are reused across repeated solves and multistart starts within the calling thread. Prepared bundles use an 8 MiB accounted-storage budget and 32-entry ceiling; programs have a separate 16 MiB budget. Keys include source expressions, variable order, native contexts, arithmetic precision/context and scoped assumptions. Starting points, bounds, scales, tolerances, counters and solver state remain private to each call; no solved answers or stability reports are cached. The accounted budgets are estimates, not a process-memory limit. Retained large-graph inspection for objectives and derivatives is included in the prepared-bundle budget; it can be reused for compilation and accounting without caching point values.
- Hessians retain exact nonzero derivative entries. Machine-precision diagonal and narrow symmetric banded systems use structured positive-definite solves and full eigenvalue calculations. Dense fallback handles wide bands and active-constraint tangent projections. Structure is symbolic, never inferred from sampled zeros; every solve rechecks scaling, bounds, stationarity and curvature. Multiprecision linear algebra remains dense.
- Large supported scalar machine objectives use a bounded native arithmetic interpreter, preserving operand order and portable exceptional/complex fallback. This reduces Python compilation overhead; derivative preparation and full curvature checks remain in the solve. See the [machine-program measurements](../development/physics-machine-program.md).
- Gradient and dynamic Hessian output vectors reuse a shared numerical program within the existing cache budget. Identical symbolic nodes are evaluated once per point; no derivative values or solved answers are retained between points. Large unsupported vectors keep the scalar evaluator fallback.
- Hessian preparation batches coupled rows through the existing native reverse-gradient engine, restricted to their symbolic dependencies. Rows with fewer than three dependent variables, or unsupported reverse rules, use scalar differentiation. All entries are still derived and checked; no sampled sparsity or symmetry assumption replaces differentiation. Shared graph inspection also reduces repeated preparation work. Dense positions stay implicit during construction until an exact zero requires an explicit layout; graph preparation avoids rescheduling visited nodes while preserving its edge limits.
- Dense constant Hessians at machine precision can use an exact affine-gradient proof and matrix-vector evaluation (at least 20 variables, at least half the entries nonzero, outside the banded route). Fully populated dense constant matrices share a read-only numeric buffer and release redundant index/constant tuples. Nonlinear, small, banded, arbitrary-precision or unproved cases retain the generic evaluator. Machine accumulation order can differ; local feasibility and full curvature checks still run.
- Machine path: SciPy SLSQP with analytic derivatives, plus up to three interior Newton refinements within the iteration budget. Exactly quadratic positive-definite objectives with affine equalities use a checked Cholesky solve when the candidate respects bounds. Other cases retain SLSQP.
- At 16..200 digits, only unconstrained/box-constrained objectives are supported: projected damped Newton, descent fallback, at most 60 backtracks per iteration. Exact bounds/scales are needed at high precision. Machine starting guesses locate a solution and are allowed.
- Variables scale by finite box width or max(1,abs(initial)); user variable_scale overrides. Constraints scale by max(1,initial magnitude,scaled gradient components); constraint_scale overrides. tol tests the scaled KKT residual and scaled violation, default 1e-8 at machine precision or 10^(-floor(digits/2)). curvature_tol uses relative spectral scale with a floor of 1; default 10^(-floor(digits/2)).
- converged means feasibility and stationarity pass and no definite negative tangent curvature was detected. Unresolved zero modes, critical cones and rank remain explicit in stability; converged alone is not proof of a minimum. Values have working digits but no guaranteed accuracy/enclosure.
- Converted FindMinimum accepts {objective,constraints}, separate {x,start} or {x,start,lo,hi} specs, WorkingPrecision, AccuracyGoal and MaxIterations. AccuracyGoal maps to absolute scaled KKT tolerance; Wolfram stopping semantics are not identical. Source exclusions need an explicit closed-domain reformulation. The plain converted result requires strict_local_minimum or estimated_local_minimum; unresolved candidates raise so their diagnostics are not hidden.

## Examples

### Basic examples

```python
r=find_minimum(x*x+y*y,[x,y],[0,0],constraints=[eq(x+y,1)])
float(r.value),r.converged,r.stability.classification
```
```text
= (0.5, True, 'strict_local_minimum')
```

```ws
findMinimum((x-2)^2,{x,0})
```
```text
{0, {x -> 2}}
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
| `max_iterations` |  | `200` |  |
| `observer` |  | `None` |  |

## Errors

- `E_UNSUPPORTED_DOMAIN`: unsupported expression, domain, constraint or precision
- `E_NUMERICAL_PRECISION`: converted local minimization did not meet independent checks

## Algorithms and credits

FLINT QQbar supplies exact algebraic roots and comparisons. Local machine optimization uses Dieter Kraft’s SLSQP through SciPy; quadratic solves use Cholesky, and the bounded multiprecision path uses mpmath projected damped Newton. See [Stage 9](../development/physics-stage9-report.md) and [credits](../development/numerical-methods-credits.md).

## Related functions

[`reduce_real`](reduce_real.md) · [`find_instance`](find_instance.md) · [`find_minimum`](find_minimum.md) · [`multistart_minimum`](multistart_minimum.md) · [`classify_extremum`](classify_extremum.md)

## Guides

[Admissibility and local optimization](guide-constraints-optimization.md)
