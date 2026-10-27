# N4a / D4a — machine boundary-value collocation

27 October 2026. This delivers the machine collocation portion of N4/D4.
`solve_bvp` and `BVPSolution` are Python APIs for real two-point ODE boundary
problems, including unknown constant parameters and normalization constraints.
Pseudo-arclength continuation, branch tracking through folds and MP collocation
remain open. Wolfbook remains a separate private companion; no release or
extension packaging is changed.

## API and numerical contract

```python
import numpy as np
from wolfsymb import solve_bvp
x = np.linspace(0., 1., 20)
s = solve_bvp(lambda x,y: np.vstack((y[1], -np.ones(x.size))),
              lambda a,b: np.array([a[0], b[0]]),
              x, np.zeros((2,x.size)))
assert s.converged
print(s(.5))  # u(.5)=1/8, u'(.5)=0
```

The installed SciPy `solve_bvp` performs fourth-order residual-controlled
collocation with a sparse Newton solve. No upstream solver code is copied.
The wrapper accepts vectorized RHS and endpoint residual callbacks; optional
state, parameter and boundary Jacobians avoid finite-difference work. Missing
Jacobians use SciPy's finite differences. See the [API](../reference/solve_bvp.md)
and runnable [normalized eigenmode example](../../examples/bvp_eigenmode.py).

All callback inputs and outputs are owned copies, including readonly/broadcast
Jacobian arrays. Results retain an owned cubic spline. `sample(points)` provides
batched full-state output, while `sol(point)` returns a `NumericArray`. Neither
permits extrapolation or precision promotion. This packet supports real machine
`digits=15` only; `certified=False` is explicit. The optional `branch_label` is
user metadata, not an inferred or proven branch identity.

Convergence requires all of:

- SciPy success and its maximum interval RMS residual at most `tolerance`;
- independently reevaluated endpoint residual at most `boundary_tolerance`;
- sampled pointwise defect `abs(y'-f)/(1+abs(f))` at most `5*tolerance`.

The independent defect uses three interior points per final interval, in chunks
of at most 1,024 points. It is neither a global error bound nor a uniqueness
certificate. Tests separately check analytic solutions and tolerance refinement.
Failed candidates require explicit `sample(...,allow_unconverged=True)` for
diagnostic evaluation; an interrupted solve may have no retained candidate.
Malformed/nonfinite callbacks and callback exceptions propagate. Nonfinite
audit defects cannot pass convergence checks.

`max_calls` counts RHS, boundary and Jacobian batches, including the final audit.
`max_nodes` bounds adaptation. Preflight caps are 128 states, 64 unknown parameters,
100,000 nodes, and 2,000,000 entries in the estimated state/local Jacobian slabs.
These constrain array sizes, not operating-system peak memory or sparse LU fill.
Output sampling also has a 2,000,000-entry cap. Explicit `abort_scope` requests
are checked at callback boundaries; one backend factorization or user callback
is not interruptible. `time_limit` does not impose a wall-clock deadline on this
Python/SciPy solve. No adaptive-iteration observer, live pause/resume, singular
term or event support is claimed.

## Validation and scaling

The selected BVP, ODE, sensitivity, observable and observer suites contain 123
tests, including 18 BVP tests. Coverage includes normalized Sturm–Liouville modes,
a boundary layer, an unstable-shooting problem, 1/4/20 unknown parameters,
20/100/500 initial mesh nodes, analytic versus finite-difference Jacobians,
Bratu upper/lower solutions from separate guesses, cancellation, input ownership,
limits, domain checks and rejection of falsely successful backend candidates.
Bratu checks use the exact hyperbolic-function family; they do not demonstrate
continuation through a fold.

For the normalized mode, tolerance refinement gives:

| Requested tolerance | Final nodes | Maximum sampled value error | Eigenvalue error |
|---|---:|---:|---:|
| 1e-4 | 30 | 2.37e-6 | 1.04e-5 |
| 1e-6 | 133 | 9.09e-9 | 1.41e-8 |
| 1e-8 | 685 | 1.09e-12 | 1.22e-11 |

The [Python receipt](../../tests/benchmarks/physics_n4a_results.json) records all
18 scaling cases, source hashes and versions. Sequential warm measurements use
five repetitions, complete solves and 501-point full-state interpolation,
including wrapper audits. Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1, macOS ARM64;
BLAS threads are limited to one. Peak process RSS was 220.3 MiB including imports
and the separate shooting comparison. Timing varies under background load.

| Case | Initial/final nodes | WolfSymb ms | Raw SciPy ms |
|---|---:|---:|---:|
| Normalized mode | 20/237 | 3.186 | 2.252 |
| Normalized mode | 500/500 | 1.198 | 0.928 |
| Boundary layer | 20/739 | 3.558 | 3.067 |
| Unstable shooting equation | 100/100 | 0.404 | 0.455 |
| 20 unknown parameters | 20/20 | 1.797 | 1.217 |
| 20 unknown parameters | 100/100 | 5.497 | 5.800 |
| 20 unknown parameters | 500/500 | 26.162 | 25.366 |

Raw SciPy omits the wrapper's validation, ownership copies and independent audit.
Small apparent wrapper wins are timing noise, not faster underlying arithmetic.
The large parameter case is dominated by the upstream solve; its wrapper overhead
is about 0.8 ms here. Batched callbacks, analytic Jacobians and vectorized output
are the current acceleration path; no GPU transfer or new native build is needed.
The normalized initial guess uses the analytic mode shape with eigenvalue 9.5,
so this is not an arbitrary-initial-guess robustness benchmark.

Existing single shooting took 189.8 ms on the unstable equation, with 46 flow
integrations. Although its sampled value error was 2.57e-9, it correctly rejected
convergence for flow amplification 4.85e9. Collocation succeeds on that workload;
this is a capability/conditioning improvement, not a timing ratio between two
accepted solutions.

## Mathematica comparison

The [reference source](../../tests/benchmarks/physics_n4a_collocation.wl) and
[receipt](../../tests/benchmarks/physics_n4a_mathematica.json) use the existing
Wolfbook kernel, Mathematica 15.0.1. No kernel was started/restarted. Whole solves
plus 501-point state output use machine `NDSolveValue` shooting, goals 11/11,
three warm repetitions, five-second per-call and 256 MiB incremental memory
caps. Solver warnings invalidate a reference. This compares different algorithms,
not identical internal error estimators; the common acceptance gate is maximum
sampled solution-value error below 1e-7.

| Workload | WS, 20 initial nodes | Mathematica shooting | Mathematica value error |
|---|---:|---:|---:|
| Normalized mode | 3.186 ms | 11.566 ms | 5.54e-8 |
| Boundary layer | 3.558 ms | 7.498 ms | 2.78e-8 |
| Unstable equation | 1.197 ms, accepted | Failed/limited reference | — |

The two successful references are about 3.6× and 2.1× slower on these fixtures.
This is not general Mathematica performance parity. The unstable reference is
excluded from speed comparisons. An earlier weaker-goal probe is retained in
`physics_n4a_mathematica_first.json`: its unstable solve emitted conditioning and
boundary warnings and had value error 0.197; its normalized-mode error also
missed the final gate. Other Mathematica methods or higher precision were not
qualified here. `messages=[]` in the strict receipt reflects warning suppression,
not evidence that a failed call emitted no warnings.

## Next delivery

N4b/D4b should add bounded pseudo-arclength prediction/correction over this
collocation foundation, with explicit step rejection and branch identity.
Acceptance requires crossing the Bratu fold, following both branches, independent
residual checks, reproducible branch data and work/storage budgets. A separate
method study must choose an MP collocation route; this machine adapter does not
settle that research choice. Modern continuation packages remain inspiration,
not implemented dependencies. See the [research register](physics-next-round-literature.md)
and [credits](numerical-methods-credits.md).
