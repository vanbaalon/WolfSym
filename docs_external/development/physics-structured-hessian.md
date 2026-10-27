# Compact Hessians and structured local optimization

**Follow-up implemented:** [shared numerical vector programs](physics-vector-programs.md) address the dense evaluator-cache bottleneck diagnosed here. This page retains its original measurements.

27 October 2026. Follow-up to [numerical preparation reuse](physics-preparation-cache.md),
measured against commit `89a0eac` with the same frozen native extension.

## Diagnosis and change

A profile of the warm 300-variable chain spent about 9 ms in stability analysis
and 6 ms in the quadratic candidate path (19 ms total under profiling). Both
rebuilt dense scaled Hessians with Python loops. Stability also multiplied by an
identity tangent basis when there were no active constraints. These profile
numbers locate costs; the unprofiled benchmark medians below measure speed.

At 1,000 variables, even diagonal objectives retained a million Hessian slots.
The prepared bundle exceeded its 8 MiB accounted budget and was rebuilt on every
call. The implementation now differentiates each gradient component only with
respect to variables actually present in it, retaining exact nonzero derivatives
and their positions. A 1,000-variable diagonal Hessian needs 1,000 second derivative
calls and slots; a nearest-neighbour chain needs 2,998. No sampled zero, small
coefficient threshold or omitted curvature direction is used. Fully dense layouts
use an implicit range of positions rather than retaining an integer per entry.

Machine arithmetic uses scalar division for positive diagonal quadratic Hessians,
banded Cholesky for narrow symmetric positive-definite Hessians, and dense Cholesky
otherwise. Affine equality candidates reuse that solve in the existing Schur
complement. Each call reapplies its own scales and rechecks bounds. No factors,
points, stability reports or answers are cached. Cached constant arrays are read-only.
The result method remains the existing `quadratic-cholesky` family label.

Unconstrained curvature uses the entire sorted diagonal, the full tridiagonal
spectrum, or the full symmetric band spectrum. Active-constraint Lagrangian
curvature and tangent projection retain dense algebra. No-active-constraint dense
curvature no longer constructs or multiplies an identity basis. Multiprecision
solving/eigensystems and nonlinear Newton refinement remain dense, but consume the
same compact symbolic layout. Banded dispatch requires exact symbolic symmetry
and half-bandwidth at most `max(1, n//4)`. This is a conservative storage/dispatch
heuristic, not a claimed universal optimal crossover. General sparse reordering,
matrix-free Newton/Krylov and GPU kernels are not implemented.

## Measurements

Authored objectives have the known minimizer `(1,...,1)`:
`sum((i+1)*(x[i]-1)^2)`, with adjacent differences for `chain`, additional
second-neighbour differences for `band2`, and `sum(x[i]-1)^2` for `dense`.
Both Python revisions run the same public-call script in separate processes;
library imports are warmed first, and seven fresh solves follow a cache-cleared
first solve. Each solve includes independent KKT and full curvature classification.
All points, objective values and spectrum lengths pass; every saved spectrum also
matches the parent dense calculation within `rtol=atol=1e-11`.

Mathematica runs fresh FindMinimum calls with accuracy/precision goals 8 on the
existing Wolfbook kernel; independent point/gradient checks occur outside its
timer. FindMinimum does not return our full stability report, so these are useful
public workflow comparisons, not identical solver contracts or isolated BLAS tests.
Only authored code was evaluated. The 1,000-variable chain's first call exceeded
25 seconds; it has no warm result and contributes no speed ratio.

| Case | Before ms | After ms | Speedup | Mathematica ms |
|---|---:|---:|---:|---:|
| diagonal20 | 0.232 | 0.182 | 1.27× | 0.267 |
| diagonal100 | 1.858 | 0.945 | 1.97× | 1.883 |
| diagonal300 | 12.261 | 1.929 | 6.36× | 13.978 |
| diagonal1000 | 360.590 | 6.374 | 56.57× | 187.263 |
| chain20 | 0.302 | 0.193 | 1.56× | 0.497 |
| chain100 | 2.024 | 0.804 | 2.52× | 2.888 |
| chain300 | 13.125 | 2.541 | 5.17× | 23.243 |
| chain1000 | 378.243 | 11.268 | 33.57× | first-call timeout (25 s) |
| band2100 | 2.088 | 0.846 | 2.47× | 4.239 |
| band2300 | 14.672 | 2.893 | 5.07× | 29.612 |
| dense20 | 0.271 | 0.223 | 1.22× | 0.296 |
| dense100 | 2.575 | 1.621 | 1.59× | 1.681 |
| dense300 | 1369.309 | 1310.324 | 1.05× | 15.580 |

The structured 1,000-variable cases improve by about 34–57× over the previous
WolfSymb implementation. The diagonal case is about 29× faster than this fresh
Mathematica measurement. The 300-variable chain is about 9× faster than Mathematica.
The 100-variable dense case is close enough that the small timing difference
should not be treated as a robust win. Dense 300 remains about 84× slower.

Cold preparation also improves on the large structured cases: diagonal 1,000
falls from about 1.20 s to 0.149 s, chain 1,000 from 1.52 s to 0.204 s. Dense 300
remains about 5 s. The legacy 63/64/65 boundary, vacuum 15/50-digit and cancellation
70-digit benchmark cases also pass, with zero warm compilations.

For diagonal/chain 1,000, the prepared cache now admits the bundle and all seven
warm calls hit it. Cache accounting includes compact positions, layouts and
NumPy buffers; it remains an estimate, not an RSS limit. The separate symbolic
LRU, native expression arena and solver temporaries remain outside that budget.
The JSON records cumulative macOS process peak RSS; it must not be interpreted
as per-case allocation or a controlled memory comparison.

## Remaining priority

Dense 300 is dominated by evaluator-program cache churn: 4,808 misses and 4,632
evictions over the eight measured solves, with no hits. Its gradient programs
cannot collectively fit in 16 MiB, so sequential evaluations evict what the next
evaluation needs. Merely widening the cache would move the cliff. The next useful
experiment is a shared multi-output derivative program with common subexpression
reuse and bounded admission, separating compile time, evaluation time and retained
storage. Keep scalar/MP fallbacks and test objectives whose gradients share little
work. This change deliberately leaves cache admission semantics unchanged.

## Validation and artifacts

The selected numerical, optimization, abort, assumption, bridge and rational-system
suite passes **304 tests**, including 11 new structured-Hessian tests. These compare
all eigenvalues with independently constructed dense matrices at several bandwidths
and scales; exercise changing nonlinear off-diagonal values, tiny negative curvature,
zero modes, indefinite fallback, affine equality solves, nonlinear Lagrangian
curvature, active/weak boxes, 50-digit arithmetic and the 1,000-variable cache fit.
The existing cache tests retain thread, precision, eviction and cancellation checks.
The find_minimum reference examples and help record were regenerated.

Artifacts in `tests/benchmarks/`:

- `physics_structured_hessian.py`: Python before/after harness, optional profile.
- `physics_structured_hessian.wl` and `.wb`: exact authored Mathematica source and
  saved notebook output; existing kernel, no process creation/restart.
- `physics_structured_hessian_before.json`, `_after.json`, `_mathematica.json`,
  `_comparison.json`: raw samples, checks, complete Python spectra and ratios.
- `physics_structured_hessian_legacy_cases.json`: fresh earlier benchmark cases;
  historical preparation-cache records remain untouched.

Recorded runtime: Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1; macOS-26.6.2-arm64-arm-64bit-Mach-O. Mathematica: 15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026).

See [numerical-method credits](numerical-methods-credits.md#structured-hessian-follow-up) for SciPy/LAPACK, NumPy, mpmath and Wolfram attribution and primary method documentation.
