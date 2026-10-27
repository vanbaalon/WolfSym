# Faster exact Hessian preparation

27 October 2026. Baseline `c4465ca`, following the
[derivative literature/code review](physics-derivative-literature-2026-10-27.md).
The native extension is identical before and after; no C++ build or new backend
is involved. This unit implements the review's native-row reuse experiment and
removes repeated graph inspection in preparation.

## Implementation and method selection

The optimizer already computed its initial gradient with the native reverse-mode
engine. It then differentiated each dependent Hessian entry separately. Now a row
with at least three dependent variables uses one native `gradient` call over just
those variables. Smaller rows retain scalar `diff`; `UnsupportedDomainError` from
a reverse row also falls back to scalar differentiation. Cancellation propagates
and failed derivative bundles are not cached.

Every entry is still derived independently of the opposite triangle. We do not
mirror entries based on an unproved symmetry assumption, drop small coefficients,
infer sparsity from point samples or allocate a dense matrix for a sparse row.
The existing exact-zero filtering, compact layout and numerical solver/stability
contracts remain in place. Rows with one or two dependencies are cheap; the cutoff
of three is conservative and informed by the probes below, not universally optimal.

The native public Hessian was also benchmarked. It computes the upper triangle
with reverse rows and mirrors it, but returns a dense matrix and recomputes the
initial gradient. It is somewhat faster on large dense derivative-only probes,
while dependency-selected rows preserve the current sparse layout and fallback
semantics. A future density-based choice requires its own end-to-end crossover.

A subsequent cold profile exposed repeated inspection of shared subgraphs.
NumericFunction holomorphy inspection and prepared-bundle cache accounting now use
one shared traversal across their roots. The quadratic check inspects each distinct
Hessian expression once. These changes affect preparation only; arithmetic order,
precision, domains, numerical result types and warm solver algorithms are unchanged.

## Derivative-only probes

Three repetitions per route, with the initial gradient and dependencies already
available for the scalar/reverse-row routes. The native dense Hessian route includes
recomputing the initial gradient and allocating its dense output. Thus these are
integration-option costs, not equal low-level kernel contracts. Results are checked
entry-for-entry for exact expression equality. They include diagonal, paired,
nearest-neighbour, wider-band and dense quadratic dependencies.

| Probe | Scalar entries ms | Reverse rows ms | Native dense Hessian ms |
|---|---:|---:|---:|
| diag100 | 0.071 | 0.112 | 1.103 |
| pair100 | 0.173 | 0.167 | 1.052 |
| chain100 | 0.292 | 0.221 | 1.109 |
| band4100 | 1.544 | 0.536 | 1.996 |
| dense20 | 1.146 | 0.188 | 0.204 |
| dense100 | 130.138 | 4.693 | 4.157 |
| dense300 | 3374.539 | 42.736 | 35.349 |

At 300 dense variables the second-derivative phase falls from about 3.37 s through
scalar calls to 43 ms through reverse rows. This is not the speedup of a whole
public solve: expression preparation, conversion, compilation and validation still
have costs. Paired rows are approximately tied, while single-variable rows favour
scalar differentiation. Sparse cases avoid dense-output allocation.

## Full public solves and Mathematica

The same harness runs in separate parent/implementation Python processes with a
frozen native binary. Objective construction and optional library imports are
outside timing. The first public call clears the Python numerical and symbolic
LRUs; it is not a fresh native expression arena or a new process per case. Seven
warm solves follow. Every solve has fresh state, independent known-point/value
checks and the complete curvature spectrum. All spectra agree with the parent
within `rtol=atol=1e-11`; all final warm compilation counts are zero.

Mathematica uses fresh symbols for each authored case and records its first and
seven warm FindMinimum calls with accuracy/precision goals 8. Verification is
outside its timer. WolfSymb includes KKT and full curvature validation in its solve;
FindMinimum does not return that report. Neither implementation's timed section
includes building the initial objective expression. These are public workflow
comparisons, not equal derivative-only contracts. All eight Mathematica cases pass.

| Case | Before first ms | After first ms | Cold speedup | After warm ms | Mathematica first / warm ms |
|---|---:|---:|---:|---:|---:|
| diagonal1000 | 104.369 | 103.413 | 1.01× | 4.856 | 176.059 / 216.281 |
| chain300 | 36.651 | 34.511 | 1.06× | 2.172 | 22.335 / 29.384 |
| band2300 | 44.732 | 50.571 | 0.88× | 2.452 | 37.395 / 30.432 |
| dense20 | 8.612 | 3.131 | 2.75× | 0.186 | 0.578 / 0.302 |
| dense100 | 187.435 | 37.523 | 5.00× | 1.055 | 1.800 / 1.778 |
| dense300 | 3861.952 | 309.586 | 12.47× | 5.831 | 15.703 / 19.985 |
| dense400 | 8837.644 | 549.365 | 16.09× | 9.830 | 47.985 / 43.115 |
| fullDense100 | 237.255 | 90.881 | 2.61× | 1.418 | 40.577 / 39.745 |

First calls on the large dense fixtures improve substantially, but still trail
Mathematica. Warm solves remain faster on these dense fixtures; this change is
not a claim of another large warm speedup. Single first-call measurements and small
warm batches vary on this non-exclusive workstation. The initial rows-only batch
showed a band2-300 warm increase; a separate 35-sample audit gave 2.342/2.372 ms
before/after, with identical Hessian-layout fingerprints. Raw batches are retained.
Structured first calls have little derivative work to remove and do not uniformly
improve in every timing sample.

The earlier dense fixture is diagonal plus a rank-one coupling. The additional
`fullDense100` control uses a deterministic, strictly diagonally dominant dense
rational matrix with varying off-diagonal couplings. It also improves, without
an objective-pattern specialization. Both its first and warm timings are shown.

The rows-only intermediate result is retained separately to distinguish the two
changes: dense 300/400 first calls were 457/809 ms after row batching alone. The
final results above additionally share preparation inspection. A profile after
row batching had 905 graph walks; after sharing it had five. Profile times include
instrumentation overhead and are not the benchmark medians. Remaining costs include
native/symbolic work, layout construction and numerical program generation. Exact
quadratic coefficient extraction and bounded prepared-program construction are
candidates for later experiments, not implementations in this unit.

## Validation and provenance

The selected numerical, optimization, cancellation, assumption, bridge and
rational-system suite passes **327 tests**, including 11 new cases. New tests
compare every Hessian entry to scalar differentiation for polynomial, nonlinear,
rational and product expressions under variable permutations; check a general
positive-definite dense quadratic at 15/50 digits; verify tiny-row dispatch,
unsupported reverse-row fallback, cancellation during preparation, and holomorphy
with shared complex outputs. Existing tests retain the 1,000-variable compact
layout/cache fit, full spectra, soft/negative modes and constrained Lagrangian
curvature. Legacy vacuum/cancellation and cache-boundary benchmarks also pass.
The find_minimum reference examples and help record were regenerated.

Artifacts under `tests/benchmarks/`:

- `physics_hessian_preparation.py`: first/warm solve harness, `--probes` for the
  three derivative routes, optional `--profile` for a cold dense-300 solve.
- `physics_hessian_preparation.wl` and `.wb`: authored Mathematica source and saved
  evaluated output on the existing Wolfbook kernel.
- `_before.json`, `_rows_only.json`, `_after.json`, `_probes.json`, `_comparison.json`
  and `_mathematica.json` with the same prefix: raw measurements and exact/spectral checks.
- `_warm_audit.py` / `_warm_audit.json`: independent 35-call audit of the intermediate
  rows-only change; the script emits one result per Python environment.
- `_legacy_cases.json`: fresh prior benchmark cases; historical files are untouched.

No downloaded notebooks were evaluated, no Wolfram process was created or kernel restarted,
and no GPU or new AD/coloring library was used. See
[method credits](numerical-methods-credits.md#native-hessian-preparation-follow-up)
for the existing native symbolic engine, shared DAG traversal and Wolfram comparison.

Runtime: Python 3.14.6, NumPy 2.5.4, SciPy 1.18.1; macOS-26.6.2-arm64-arm-64bit-Mach-O. Mathematica: 15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026).
