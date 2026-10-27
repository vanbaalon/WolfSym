# Dense affine gradient preparation

27 October 2026. Baseline `7f8c8d0`, after the native Hessian-row optimization.
This unit reduces numerical preparation and repeated evaluation costs for dense
quadratic objectives. It also fixes a severe repeated-solve cache cliff at 600
variables. All Python comparisons use the same frozen native binary.

## What changed

The exact gradient and every Hessian entry are still computed by the existing
symbolic derivative engine. When the Hessian is constant, a shared DAG pass proves
that each gradient component is affine and computes its constant term exactly.
Only sums and products with at most one variable-dependent factor qualify.
Dependent powers/calls and unbound symbols reject the shortcut; no sampling or
small-coefficient cutoff is used. The machine evaluator then computes `H @ x + b`,
reusing the already prepared, read-only Hessian and adding one read-only bias vector.
The original objective expression remains the value evaluator.

Selection is conservative: machine precision, at least 20 variables, at least half
of Hessian entries nonzero, and no selected banded representation. A prototype
crossover audit with five cleared-cache and 21 warm calls per mode found benefits
at the tested sizes 20, 32, 48, 64, 100 and 300. The lower cutoff is the smallest
size tested, not a universal optimum; the density guard is a heuristic. Sparse and
banded systems, smaller systems, arbitrary precision, and unproved affine syntax
retain the generic derivative evaluator. A bias outside finite machine range also
falls back. There is no new public expression or result type.

A fully populated dense Hessian now uses its implicit row-major layout directly,
without redundant row/column/mask arrays. Constant dense Hessians release the
intermediate repeated-index and expanded-constant tuples once the numeric matrix
exists. Their value sequence is a read-only view of that matrix. Exact Hessian
entries share one Python Expr wrapper per distinct expression, in addition to
existing native DAG sharing. Dynamic dense matrices can also reshape directly;
compact banded layouts remain available.

Cache accounting now reflects the actual retained representation: one Expr tuple
for a full constant dense matrix, distinct graph nodes and the numeric buffer.
The affine bias is counted, and its matrix aliases the existing Hessian buffer.
The preparation budget remains 8 MiB; the program budget remains 16 MiB. These are
accounting estimates, not strict process-memory bounds. Oversized entries still
bypass admission. No point values, solutions or factorizations are cached.

## Why the 600-variable case was slow

The previous shared vector compiler rejects vectors above its argument-edge limit.
At 600 dense variables this sent the gradient to scalar compilation. Its programs
churned through the 16 MiB cache, while the redundant dense preparation exceeded
8 MiB and was rebuilt on every solve. The diagnostic warm call compiled **1,201**
programs; preparation recorded nine bypasses in nine calls.

The final representation accounts for **6,337,432 bytes** in preparation and
512,420 bytes in the objective-program cache on this fixture, with no bypasses or
evictions. The warm diagnostic call compiles **zero** programs. Its dramatic warm
speedup is removal of cache thrashing, not a comparable speedup of matrix algebra.
The full spectrum and candidate validation still run every time.

## Full solves and Mathematica

Timings below are milliseconds. Objective construction and optional library imports
are excluded. The first Python call clears numerical and derivative caches; native
expression arenas and imports remain warm. Warm figures are medians of seven fresh
solves. Mathematica uses fresh symbols and goals 8, with known-point/value and
gradient checks outside timing. WolfSymb includes its KKT and full curvature report
inside the solve; FindMinimum does not return that report. These are public workflow
comparisons, not equal low-level kernels.

| Case | Before first | After first | Before warm | After warm | Mathematica first | Mathematica warm |
|---|---:|---:|---:|---:|---:|---:|
| diagonal1000 | 128.585 | 98.974 | 5.510 | 4.750 | 242.479 | 189.493 |
| chain300 | 46.607 | 33.720 | 2.190 | 2.137 | 22.719 | 23.179 |
| band2300 | 47.283 | 41.127 | 3.684 | 2.392 | 32.165 | 30.252 |
| dense20 | 5.840 | 2.188 | 0.366 | 0.175 | 0.611 | 0.310 |
| dense100 | 46.418 | 23.188 | 1.168 | 0.672 | 1.924 | 1.708 |
| dense300 | 313.575 | 184.743 | 5.731 | 3.496 | 16.164 | 16.633 |
| dense400 | 647.527 | 319.969 | 13.284 | 5.461 | 51.175 | 54.213 |
| fullDense100 | 91.787 | 73.895 | 1.356 | 0.955 | 47.335 | 47.652 |
| dense600 | 6782.019 | 754.096 | 6344.947 | 11.693 | 114.143 | 97.525 |
| fullDense200 | 350.061 | 307.946 | 4.090 | 2.761 | 209.423 | 212.826 |

The 300/400-variable dense first calls improve by about 1.7×/2.0× in this run.
The 600-variable case improves from 6.78 s to 0.75 s first, and 6.34 s to 11.69 ms
warm (about 543× warm). Its warm solve is about 8.3× faster than Mathematica; its
first call remains about 6.6× slower. All tested warm cases are faster than the
corresponding Mathematica workflow here, but most dense first calls remain slower.

The `dense` cases are diagonal-plus-rank-one quadratics. The `fullDense100/200`
controls use a deterministic, strictly diagonally dominant general dense rational
matrix, with known minimum at all ones. The implementation never assumes low rank.
The general dense 200-variable case improves only modestly on first use; objective
inspection and exact derivatives remain significant costs. Diagonal/chain/banded
routes are unchanged algorithmically; their timing differences should be treated
as run-to-run variation, not claimed gains. The archived initial-after run shows
such variation too; the final run follows the machine-range fallback fix.

## Validation and remaining work

336 selected regression tests pass, including nine new tests for exact affine
recognition, independent 50-digit derivative comparisons, reversed variable order,
changed starts, scaling, affine equalities, active boxes, indefinite curvature,
arbitrary-precision/nonlinear fallback, range failures, cancellation, read-only
shared storage and cache admission at 600 variables. All ten paired benchmark
spectra match the baseline within `rtol=atol=1e-11`, with known solutions checked.
Legacy 63/64/65-variable, vacuum 15/50-digit and cancellation 70-digit cases pass
with zero warm compilations. The authored Mathematica notebook verifies all cases
without messages through the existing Wolfbook kernel.

Matrix-vector accumulation can round differently from scalar DAG evaluation.
This is a machine-precision optimization, not a reassociation change to the
arbitrary-precision evaluator. Independent feasibility/stationarity/full-curvature
checks remain numerical local evidence, never interval or global certification.

The next target is cold derivative and objective preparation. Sparse coloring,
Hessian-vector products and GPU compilation from the recent literature review
remain proposals; this unit implements none of them. A general quadratic
coefficient extractor was probed but did not justify replacing the existing native
derivative route. Further work should preserve a general dense control, nonlinear
fallbacks, precision contracts and explicit cache-budget tests.

## Artifacts and credits

`tests/benchmarks/physics_affine_gradient.py` reuses the preceding Hessian harness
and adds the 600-variable and general dense 200-variable cases. Its before/after,
initial-after, comparison, crossover and legacy-case JSON files retain raw samples,
cache diagnostics and native-binary identity. The crossover script disables only
the affine route; its archived measurements precede the dense storage compaction.
The `.wl`, saved `.wb` and Mathematica JSON retain the authored comparison.

The affine identity is standard quadratic algebra, implemented here without copied
external code. Numeric matrix-vector evaluation uses NumPy's `@`/`matmul`, which
uses optimized BLAS when possible: [NumPy documentation](https://numpy.org/doc/stable/reference/generated/numpy.matmul.html).
Existing NumPy/SciPy, mpmath, FLINT/Arb, native reverse-mode and Wolfram Research
credits remain in [numerical-methods-credits.md](numerical-methods-credits.md).
No new package, GPU backend or WolfNum dependency is introduced.
