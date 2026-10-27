# Lower first-call preparation overhead

27 October 2026. Baseline `98b1e40`, after dense affine gradient preparation.
The native binary is identical in the paired runs. This unit removes redundant
Python traversal and layout work; the symbolic derivative engine, numerical
solver, precision policy and complete curvature checks remain in place.

## Changes and invariants

- Dependency sets equal to the complete variable set use the existing variable
  order directly. Partial sets and sets containing parameters still filter and
  sort by the requested variable order.
- Dense nonzero Hessian rows accumulate values without constructing an index
  dictionary. Positions remain implicit until a missing entry is encountered;
  then all preceding full rows receive their explicit positions. Narrow layouts
  still undergo exact symmetry checking before banded dispatch. This does not
  infer sparsity from samples or mirror derivatives instead of computing them.
- Shared DAG traversal no longer schedules children already visited. It preserves
  child-before-parent order, output ordering and cancellation checks. Node and
  argument-edge limits still count every node/edge in the represented graph,
  including edges to already visited children.
- Affine-offset extraction normalizes exact zero once per node and omits those
  zero contributions from exact sums. This is exact symbolic preprocessing;
  small nonzero coefficients are retained. Numerical arithmetic order is not
  changed by this unit.
- The affine density guard now implements `2*nonzeros >= n*n`, so an odd-sized
  matrix just below half density cannot enter the shortcut through integer
  truncation. The preceding documentation's at-least-half rule now holds exactly.

No cache budget, output type, backend, approximation or public option is added.
The changes apply to ordinary expressions and internal preparation layouts.

## Profile evidence

Separate cProfile runs use the same 600-variable fixture and warmed imports with
Python preparation caches cleared. These are diagnostic profile times, not the
wall-time benchmark below. Cumulative rows overlap and must not be added together.

| Profile component | Before seconds | After seconds |
|---|---:|---:|
| Whole solve under profiler | 1.056 | 0.711 |
| Derivative/layout preparation | 0.495 | 0.379 |
| Affine offset proof/extraction | 0.280 | 0.132 |
| Four shared DAG traversals combined | 0.250 | 0.123 |
| 601 native gradient calls combined | 0.193 | 0.194 |

Recorded calls fall from 4,632,134 to 2,099,523. The native derivative phase is
unchanged; the improvement is predominantly Python work around it. A full dense
600-variable layout no longer constructs a temporary 360,000-entry index table.
The retained cache layout and budget remain the same as in the preceding unit.

## Paired public timings and Mathematica

Milliseconds below. Objective construction and optional library imports are
outside timing. First calls clear Python numerical and derivative caches; this
is not a fresh process/native arena per case. Warm figures are medians of seven
fresh solves, with no answer cache. Known point/value checks and all curvature
spectra are verified. Mathematica uses fresh symbols and goals 8; its gradient
checks are outside timing. WolfSymb includes feasibility/KKT and the full curvature
report inside the solve; FindMinimum does not return that report. These compare
public workflows rather than identical low-level kernels.

| Case | Before first | After first | Before warm | After warm | Mathematica first | Mathematica warm |
|---|---:|---:|---:|---:|---:|---:|
| diagonal1000 | 100.033 | 99.286 | 4.964 | 4.689 | 255.975 | 241.614 |
| chain300 | 35.075 | 34.486 | 2.227 | 2.173 | 31.743 | 31.409 |
| band2300 | 42.544 | 40.739 | 2.514 | 2.435 | 40.299 | 42.511 |
| dense20 | 2.353 | 2.053 | 0.144 | 0.130 | 0.765 | 0.312 |
| dense100 | 24.063 | 20.729 | 0.705 | 0.683 | 2.417 | 2.117 |
| dense300 | 195.586 | 150.042 | 3.526 | 3.322 | 20.563 | 21.121 |
| dense400 | 345.990 | 256.963 | 5.743 | 5.473 | 49.830 | 50.638 |
| fullDense100 | 76.860 | 68.827 | 0.986 | 0.987 | 47.023 | 42.654 |
| dense600 | 740.712 | 579.817 | 11.963 | 11.722 | 122.301 | 129.323 |
| fullDense200 | 325.960 | 316.207 | 2.735 | 2.793 | 181.887 | 224.590 |
| quartic40 | 12.090 | 12.110 | 5.125 | 5.490 | 4.997 | 2.019 |

First calls improve by **23% at 300 variables, 26% at 400 and 22% at 600** on the
shared dense quadratic fixtures. The 600-variable first call is now 580 ms,
versus Mathematica's 122 ms: still about 4.7× slower. Its warm solve remains about
11.7 ms, versus 129 ms in this Mathematica run. Warm algorithms are unchanged;
small warm timing differences are not claimed as gains.

The `dense` cases are diagonal-plus-rank-one quadratics. General dense controls
use deterministic strictly diagonally dominant rational matrices, with all-ones
known minima. `fullDense100` improves about 10% on first use; `fullDense200` only
about 3%, small enough to be sensitive to run-to-run variation. The nonlinear
`quartic40` control adds `(sum(x_i-1)/40)^4` to the weighted diagonal quadratic.
Its first-call cost is essentially unchanged, and Mathematica is faster both
first and warm. No universal speedup or complete Mathematica performance parity
is claimed. Diagonal/chain/banded costs change little in this run.

## Validation

**346 selected regression tests pass**, including ten new cases checking shared
DAG ordering and edge limits, deep iterative traversal and cancellation, missing
Hessian entries after initial full rows, reversed variables, external parameters,
tiny exact offsets, and the odd-dimension density boundary. Existing nonlinear,
Arb fallback, arbitrary-precision, complex, constrained, cache and abort tests pass.

All eleven benchmark cases validate, all spectra agree with the parent within
`rtol=atol=1e-11`, and all diagnostic warm compilation counts are zero. Historical
63/64/65-variable, vacuum 15/50-digit and cancellation 70-digit cases also pass
with zero warm compilations. The authored Mathematica notebook verifies all cases
without messages on the existing Wolfbook kernel. No downloaded notebook runs.

## Remaining bottleneck and next experiment

The general dense 200-variable profile records 128 ms in four graph traversals,
96 ms in program compilation and 53 ms in native gradient calls, within 387 ms
under the profiler. Traversal and compilation now deserve a separate experiment
on general dense objectives, rather than extrapolating the shared dense result.

Two concrete options are bounded reuse of inspected DAG nodes between validation
and compilation, and lowering directly from the native coefficient/factor
representation. In `bindings/module.cpp`, `args_of` deliberately exposes Add
coefficients as scaled expression terms for the public argument view; a numeric
lowerer could avoid repeated conversion through that view. These are proposals,
not implemented methods or promised speedups. Any retained preparation must be
included in cache accounting and tested under eviction, precision/context changes,
unsupported heads and cancellation.

The earlier sparse-coloring, HVP and GPU literature remains relevant to separate
workloads. It is not the source of this unit's measured gain, and no such backend
is implemented here.

## Artifacts and credits

`tests/benchmarks/physics_preparation_traversal.py` contains the public comparison;
its before/after/comparison JSON files preserve raw samples, full spectra, cache
statistics and native-binary hashes. The profile script and three profile JSON
files retain the diagnostic evidence. The `.wl`, saved `.wb` and Mathematica JSON
retain the eleven-case comparison; the legacy JSON records precision/cache checks.

These changes use standard memoized DAG traversal, implicit row-major indexing
and exact-zero elimination, implemented within WolfSymb's existing code. They are
not a new differentiation algorithm and copy no external implementation. Existing
NumPy/SciPy, mpmath, FLINT/Arb, native reverse-mode and Wolfram Research attribution
continues in [numerical-methods-credits.md](numerical-methods-credits.md). The
[dated literature review](physics-derivative-literature-2026-10-27.md) continues to
distinguish researched proposals from delivered algorithms.
