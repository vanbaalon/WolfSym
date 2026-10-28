# Numerical acceleration after Stage 5

27 October 2026: R1–R2 are implemented; [R2 performance follow-up](physics-r2-performance.md) now batches fitting/interpolation and measures up to 16384 samples. [R3a polynomial events](physics-r3-events.md) is implemented; [D1 MP stiff-method study](physics-r3b-method-study.md) is delivered; [D2 opt-in real MP Radau](physics-r3b-adaptive.md) is implemented with dense controls, bounded Newton/factor reuse and resource-limited validation. Automatic selection remains unchanged; [D3 smooth sensitivities](physics-d3-sensitivities.md), shooting Jacobians and declared inverse branches are implemented; [N4a machine BVP collocation](physics-n4a-collocation.md) and [N4b continuation](physics-n4b-continuation.md) are implemented. [N5a dyadic MP dense output](physics-n5a-dyadic-dense.md) is delivered (28 October); [N5b polynomial/rational Taylor coefficient kernels](physics-n5b-taylor-kernel.md) are delivered; [N5c native MP Radau assembly/factors/checked solves](physics-n5c-radau-native.md) are delivered. Broader MP collocation and structured Radau factorization remain open.

**Next numerical round (27 October 2026):** [body-based gap review and R1–R10 plan](physics-numerics-round2-plan.md), with 100 hash-verified notebooks, 137 reviewed code cells across 33 numerical-workflow notebooks, 13 authored API probes, and a [primary-source algorithm/package and credit ledger](physics-numerics-round2-literature.md). R1 ODE formulation/composition and R2 fitting are implemented; R3a events are implemented; R3b and R4–R10 remain planned.

**Native machine-arithmetic follow-up:** [bounded scalar instruction evaluation](physics-machine-program.md) reduces general dense 100/200-variable cold calls by 31–32% in an alternating audit. Fresh Mathematica comparisons and ordered-arithmetic fallback tests are recorded; shared dense first-use costs remain open.

**Bounded graph-inspection follow-up:** [reuse of large validated DAGs](physics-numeric-inspection.md) reduces general dense cold calls by about 10–11% in a balanced audit, with explicit metadata budgets. A slower summation compiler experiment was rejected; dense first-use parity with Mathematica remains open.

**First-call preparation follow-up:** [implicit dense layout construction and reduced DAG traversal](physics-preparation-traversal.md) reduce the shared dense first-call cost by 22–26% at 300–600 variables. General dense gains are smaller; the nonlinear control and dense first calls remain behind Mathematica.

**Dense affine gradient follow-up:** [exact affine preparation and compact dense storage](physics-affine-gradient.md) remove the 600-variable cache cliff, with first/warm Mathematica comparisons and full curvature checks. Dense first-use costs remain a priority.

**Native Hessian preparation follow-up:** [dependency-selected reverse rows and shared graph inspection](physics-hessian-preparation.md) implement the first literature-review experiment, with first-call and warm Mathematica comparisons.

**Literature and next experiments (27 October 2026):** [derivative-preparation review](physics-derivative-literature-2026-10-27.md) checks 2024–2026 primary sources and existing native reverse-mode code. Native row reuse is now measured and implemented in the follow-up above; sparse coloring and compiler/GPU methods remain proposals.

**Shared vector-program follow-up:** [joint numerical evaluation](physics-vector-programs.md) removes gradient-program cache churn in the 300/400-variable dense benchmarks, with fresh Mathematica comparisons and bounded scalar fallback.

**Structured Hessian follow-up:** [compact derivative layouts and banded linear algebra](physics-structured-hessian.md) extend the cache work to 1,000-variable diagonal/chain systems, retaining all curvature eigenvalues. Its dense evaluator-cache diagnosis is addressed by the later vector-program follow-up.

**27 October 2026 follow-up:** [numerical preparation and cache reuse](physics-preparation-cache.md) removes the 64-entry program-cache cliff and reuses local-optimization derivative bundles. These are new measurements; earlier tables below remain unchanged.

The implementation order is native batched interpolation, native bracketed roots
with method comparisons, safeguarded Taylor-mode Halley, then mixed-precision and
sparse system solves. Each completed part is committed independently.

See [numerical-method credits and provenance](numerical-methods-credits.md) for
algorithm authors, library backends and the scope of each research adaptation.

## Part 1: prepared native interpolation

Implemented `InterpolatingFunction.evaluate_many(points, digits=15, order=0)`.
The result is a `NumericArray` of shape `(len(points), *interpolant.shape)`.
Orders 0–3, nonuniform knots, unsorted queries, complex vector data, and explicit
polynomial extrapolation are supported. For example:

```python
from fractions import Fraction
import wolfsymb as w
f = w.interpolation([0, 1, 2], [0, 1, 8], derivatives=[0, 3, 12])
y = f.evaluate_many([Fraction(1, 3), Fraction(3, 2)], digits=80)
dy = f.evaluate_many([Fraction(1, 3), Fraction(3, 2)], digits=80, order=1)
```

Machine batches use C++ doubles. Multiprecision uses contiguous FLINT `nfloat`
coefficients, following Johansson's [2025 vector-friendly floating-point work](https://www.lix.polytechnique.fr/max/max-web/max/events/2025/aca-2025-ss15-abstracts/abstract-Fredrik_Johansson.pdf).
At 50/80 digits the native arithmetic has 256/384 bits, including guard precision.
Exact rational query inputs pass directly to FLINT, avoiding an mpmath/decimal
round trip at every point. Multiprecision scalar calls also use this backend.
Older FLINT builds without nfloat, or requests above 1200 digits, retain the Python
fallback. The machine scalar path retains its small-call implementation.

No precision promotion or certification is implied. Data precision limits,
finite real query checks, domain rejection, separate source/interpolation errors,
and explicit lossy NumPy conversion are retained. Knots which collapse at the
working precision are rejected. Native tables are cached by precision/order with
bounded cache size; mutable scratch belongs to each call.

### Validation and observed timings (2026-10-27)

25 new test cases exercise 15/50/80/1200-digit native evaluation, 1300-digit
fallback, derivatives, exact endpoint conventions, close knots, complex vectors,
empty queries, and invalid input. The 27 Stage-5 tests and 27 frozen Mathematica
checks also pass. Broader integration checks exposed six stale Stage-1 tests which
still treated `HarmonicNumber` as unsupported after Stage 4 implemented it; these
fixtures now use an explicit unknown `System` symbol, preserving their rejection,
source-location and no-session-mutation assertions.

Fresh Mathematica 15.0.1 comparisons use the existing Wolfbook kernel and the
committed `physics_acceleration_interpolation.{py,wl}` drivers. They test 129 knots
and batches of 100 and 10,000 varying, unsorted points. Python includes exact input
conversion and public result construction; Mathematica maps over preconverted
inputs. Every Python output is checked against an independent exact rational
polynomial/linear reference at higher precision. Prepared-data construction and
display are excluded in both systems. The frozen JSON records methodology and
versions; timings are observations on a shared machine.

For 10,000-point batches, microseconds per point:

| Case | Digits | WolfSymb | Mathematica | Mathematica / WolfSymb |
|---|---:|---:|---:|---:|
| Linear | 15 | 1.81 | 0.53 | 0.29x |
| Linear | 50 | 3.39 | 1.20 | 0.35x |
| Linear | 80 | 2.12 | 1.21 | 0.57x |
| Hermite | 50 | 1.93 | 2.11 | 1.09x |
| Hermite | 80 | 2.21 | 2.12 | 0.96x |
| Hermite derivative | 50 | 1.97 | 2.32 | 1.18x |
| Hermite derivative | 80 | 2.19 | 2.45 | 1.12x |

The earlier Stage-5 multiprecision scalar interpolation cost roughly 13–14 µs;
a focused varying-point microbenchmark now measures about 3.5–3.7 µs for scalar
calls and 1.8–2.0 µs in native batches. The more extensive benchmark above uses a
wider, unsorted query distribution. Hermite and derivative batches approach or
slightly beat Mathematica, but machine and multiprecision linear interpolation
remain slower. There is no all-cases-faster claim. Python conversion and individual
`NumericValue` construction now dominate cheap linear interpolation; packed output
storage is a separate potential follow-up, not silently substituted for the public
result type.

## Part 2: native bracketed roots

`find_root(..., bracket=(a,b), method='auto')` now uses native ITP for supported
real scalar expression DAGs at 2–1200 digits. Supported operations are arithmetic,
integer and real powers, exp/log, sin/cos/tan and hyperbolic functions. Constants
are prepared once, and iterations never call back into Python. The native loop
releases the GIL and checks the existing abort/deadline controls. Unsupported
expressions retain safeguarded Newton (multiprecision) or SciPy Brent (machine).

Explicit Python methods are `itp`, `bisect`, `newton`, `brent`, and `toms748`.
ITP and bisection also have portable callback paths; the two SciPy methods are
machine precision only and reject precision promotion. ITP uses the published
interpolate–truncate–project construction with k1=0.2/initial_width, k2=2 and n0=1;
see the [primary implementation documentation](https://paulnorthrop.github.io/itp/reference/itp.html).
The projection budget uses a conservative fixed absolute tolerance. The residual
test remains mandatory, so a narrow bracket around a discontinuity cannot by
itself report convergence. The native loop validates the actual serialized output
point, counts that evaluation, and preserves explicit evaluation/iteration,
stagnation, nonfinite and output-precision failure reasons. These are uncertified
point estimates; continuity is still an input assumption.

18 additional tests cover method agreement, powers and elementary heads, sign
orientation, poles, deadlines, domains, insufficient budgets, callbacks and output
rounding. The existing 27 numerical workflow tests pass, as do the 27 frozen
Stage-5 reference checks. The broader selected regression set contains 257 cases.

The new root benchmark has six functions at three precisions, with a 500-iteration
budget: cosine, cubic, exponential, flat seventh-order zero, oscillatory sine,
and logarithm. It compares ITP, safeguarded Newton and bisection at all precisions,
and SciPy Brent/TOMS 748 at machine precision. Root error and residual are checked
independently at digits+40; raw times and evaluation counts are committed. The
flat-root Newton cases can reach the iteration budget and are reported as such.
Mathematica Brent also reaches that budget at 80 digits on the flat case; its
failure is recorded and excluded from speedup ratios.

Native ITP has lower observed medians in 9/17 comparisons where both it and
Mathematica converged. Representative microseconds per public solve:

| Case | Digits | Native ITP | Previous safeguarded Newton | Mathematica Brent |
|---|---:|---:|---:|---:|
| Cosine | 15 | 16.6 | 29.0 | 25.3 |
| Cosine | 50 | 45.5 | about 220 | 45.2 |
| Cosine | 80 | 40.4 | about 270 | 39.5 |
| Cubic | 80 | 32.9 | see raw results | 36.5 |
| Exponential | 50 | 31.3 | see raw results | 37.7 |
| Flat zero | 50 | 95.8 | iteration-limited | 1210.6 |

ITP substantially improves the old multiprecision loop but does not beat
Mathematica on every function. Remaining overhead includes conversion/reporting
and extra iterations near a flat or nearly rounded zero. Higher-order iteration
is evaluated in Part 3 below; no root-result cache or reduced accuracy target is used.

## Part 3: fused Taylor-mode Newton and safeguarded Halley

Added `find_root(expr, x, initial, method='halley', digits=...)` for the native real
scalar operation set. A single DAG pass propagates the value, first derivative and
second derivative. This applies the scalar Taylor-mode approach discussed by
[Tan et al. (2025)](https://arxiv.org/abs/2501.16895); it does not implement their
full multivariate solver or construct a Hessian. Native Newton propagates only
first derivatives, providing a fair lower-order control. The automatic scalar
path now uses native Newton when eligible, retaining existing callbacks,
complex/system handling and unsupported-head fallbacks.

Halley rejects a zero denominator or a step more than twice the Newton step. Both
methods backtrack for strict residual decrease, and an unsuccessful Halley search
tries Newton before reporting stagnation. Domain failures during trials backtrack;
precision, work budgets, cancellation, residual/step stopping and serialized-point
checks remain enforced. Halley currently requires a real unbracketed initial
point, no explicit user domain, and supported native operations; unsupported use
is rejected rather than silently changing methods.

Ten new tests independently compare the Taylor derivatives with mpmath derivatives
for products, powers, exp/log and trigonometric/hyperbolic functions at 15/50/80
digits, then check roots, safeguards, budgets and output rounding. The broader
selected set now passes 267 tests, plus 27 frozen Stage-5 checks.

The fresh six-function benchmark includes a scalar backward-Euler stiff step,
`1001 u - 1 - u^2/10 = 0`. All 36 native Newton/Halley cases pass independent root
and residual checks. Both methods have lower observed medians than Mathematica's
automatic FindRoot in all 18 matched cases. Halley ranges from about 2.0x to 8.0x
faster than that Mathematica baseline. These are prepared native programs versus
warm FindRoot calls, with construction excluded from Python timings, not a claim
about one-off compilation or arbitrary functions.

At 80 digits, native Newton/Halley take 32.2/29.5 µs for cosine (Mathematica 159.1),
23.5/24.0 µs for the cubic (166.9), and 28.8/25.1 µs for logarithm (167.5).
Halley uses fewer iterations in every benchmark case, but can still cost slightly
more than Newton on a cheap polynomial. Consequently automatic local solving
keeps native Newton; Halley is explicit. Exact timings and work counts are in
`physics_acceleration_halley_results.json`.

## Part 4: mixed-precision refinement and sparse systems

Added `find_root(..., linear_solver='auto'|'dense'|'mixed'|'sparse')` for systems.
Tiny dense 1x1/2x2 steps retain the existing direct routines. Larger machine dense
steps use a reused SciPy LU factorization and LAPACK reciprocal-condition estimate,
removing the previous separate SVD solely for condition estimation. Explicit
`mixed` uses single factors and double residuals; it checks backward error and
falls back to double LU if the factors are unsuitable or refinement stagnates.

For multiprecision systems, `auto` and `mixed` factor a double approximation,
then compute residuals against the original working-precision matrix and accumulate
high-precision corrections. Real residuals use contiguous FLINT nfloat data where
available. Python dyadic mantissas transfer directly to native arithmetic (a binary
transfer on Python >=3.13, exact integer-string transfer on older versions), avoiding
rounded decimal matrix conversion. Small corrections are normalized before the
machine solve so even a 1e-350 right-hand side need not underflow. Poor conditioning,
nonfinite factors or failed refinement trigger full-precision mpmath LU. Complex
and very-high-precision cases retain the portable residual calculation.

This follows the verified-refinement principle in
[Kelley's mixed-precision Newton work](https://arxiv.org/abs/2307.16051), with a
CPU double/multiprecision variant for our 50/80-digit contract. It does not claim
that a low-precision factorization alone supplies higher-precision answers, nor
implement the paper's half-precision/GMRES combination. Root residual checks still
apply to the actual serialized returned values.

Supplied SciPy sparse Jacobians retain sparse storage through factorization and
condition estimation. Sparse symbolic Jacobians are also selected for machine
systems of at least 32 variables with at most 20% structural nonzeros. Dense NumPy
Jacobian arrays avoid scalar-by-scalar Python conversion. Sparse solving currently
supports machine precision; higher-precision sparse inputs are rejected. There is
no coloring, matrix-free Krylov solve or GPU backend in this part. Sparse structure
and factor reuse are the implemented ingredients inspired by
[NonlinearSolve.jl (2024)](https://arxiv.org/abs/2403.16341).

`RootResult.linear_solver` reports the selected backend/fallback;
`linear_refinements` counts corrections in successful refined steps. NumPy
float16/float32 data now retain their 3/6-digit source limits, so a low-precision
callback cannot silently advertise a 15-digit Jacobian. Missing optional SciPy
preserves the existing dense NumPy/mpmath paths for `auto`/`dense`.

19 new system tests cover machine/50/80-digit solves, independent residuals,
ill-conditioned fallback, a 1e-350 right-hand side at 400 working digits, complex
refinement, sparse nonlinear systems, symbolic sparsity, source precision, native
transfer validation and an 80-digit nonlinear system. The numerical and selected
integration regression set now contains 286 tests. The benchmark includes dense
matrices through 128x128 and sparse matrices through 8192x8192. It also solves
nonlinear sparse systems through 8192 variables, independently checking the
known solution and residual.

Representative recorded costs:

| Workload | New path | Earlier Python path | Mathematica |
|---|---:|---:|---:|
| Dense 64x64, 80 digits | about 6.8 ms | about 744 ms full MP LU/condition | about 2.0 ms |
| Dense 128x128, 80 digits | about 16 ms | about 64 ms with Python refinement residuals | about 5.7 ms |
| Sparse linear 8192x8192 (tridiagonal specialization) | about 0.24 ms | about 2.3 ms general sparse LU | about 0.143 ms |
| Nonlinear sparse 8192 variables | about 0.076 s | not benchmarked | not benchmarked |

The machine single-factor experiment was slower on this host and remains opt-in;
automatic machine systems use double/sparse LU. Multiprecision refinement produces
a large improvement over the old Python path but still trails Mathematica on these
dense linear-step tests. Large nonlinear sparse timings are scaling/correctness
results, not Mathematica speed comparisons. The committed JSON separates those
measurements. No GPU was needed or used for these CPU-oriented improvements.

A final structural specialization detects strictly diagonally dominant tridiagonal
Jacobians, uses banded LU, and obtains a condition bound from the row-dominance
margin. Off-band nonzeros, insufficient dominance and large condition bounds
retain general sparse LU. This reduced the 8192x8192 linear step to about 0.24 ms.
Mathematica remains faster at about 0.143 ms on the same prepared banded matrix.

After integrating the concurrent core commit, the exact combined tree passes
504 selected tests (3 existing skips) and all 27 frozen Stage-5 reference checks.
The seven numerical reference pages and their runnable examples were regenerated.

The wider documentation audit still has pre-existing failures outside these
numerical pages: the latex page_width example, missing Stieltjes help/script
coverage, six older option-example gaps, and an undefined `s` in the definite
integration guide. Numerical result classes now resolve to their documented
factory/reference pages; result-only linear diagnostics are explicitly exempt
from constructor-option examples, following the existing Ball metadata rule.


## Round-two numerical compositions

[R2 observables, fitting and interpolation](physics-round2-r2-observables.md) adds
SVD fitting, bounded machine residual minimization, numerical-observable extrema
and declared interpolant methods/integration. It measures linear-design residual
reuse on 16/256/4096 samples and reports the remaining Mathematica gap explicitly.
No GPU backend or new native dependency is introduced.

The [R2 performance follow-up](physics-r2-performance.md) retains full outputs and
reports roughly 5× machine fit and 3× interpolation speedups against frozen R2,
with substantial desktop timing variation and a remaining Mathematica gap.

[R3a events](physics-r3-events.md) adds bounded Bernstein/native root isolation,
integer-scaled polynomial preparation and explicit fallback diagnostics. It finds
multiple/grazing roots in supported steps; general MP stiffness remains open.


The [D3 dense Taylor follow-up](physics-d3-sensitivities.md#dense-taylor-optimization-follow-up--27-october-2026)
profiles repeated dense queries and reuses FLINT nfloat for prepared polynomial
evaluation. The 20-parameter MP control improves 2.72x with unchanged targets;
Mathematica still leads that warm comparison by about 3.2x. Ordinary MP Taylor
solutions also benefit. Degree/precision bounds, old-native fallback, resource
receipts and library credits are recorded in the report.


[Next-round plan](physics-next-round-plan.md), 27 October 2026: add a bounded live
calculation interface, steppable jobs and reusable diagnostics; then pursue BVPs,
remaining MP preparation/factorization costs, derivatives of observables and
operator actions. The [research register](physics-next-round-literature.md)
reviews recent Levin, Krylov and rational-approximation work, with explicit
experiments and attribution rather than assumed speedups.

## Native migration after N5c (28 October 2026)

N5c removes Python dense iteration-matrix construction, LU, triangular solves and
linear residual products on the supported path. The public API and Newton/adaptive
control remain Python. The next measured migration is stage residual/update/norm
kernels, then Radau dense-output preparation/evaluation, and eventually a native
Newton trial for supported compiled RHS/Jacobians. Preserve exact input precision,
abort boundaries and a tested portable fallback at each step. Do not describe the
solver as fully native; the [N5c report](physics-n5c-radau-native.md) records the
actual boundary and full-output comparisons.

## N5d stage and dense kernels (28 October 2026)

[N5d](physics-n5d-radau-stages.md) now moves stage residuals, scales, correction
norms/updates and Radau dense preparation/evaluation into C++/FLINT arf. Native
buffers survive Newton iterations; dense polynomials own their coefficients and
export them lazily. Operation-order comparisons and exponent-spread fallbacks
preserve the portable calculation. Tableau construction, callbacks and adaptive
orchestration remain Python; the earlier N5c migration outline is now partly done.
Next profile bounded tableau reuse and native RHS/Jacobian execution before moving
an entire Newton trial. The report includes full-output and large-stage benchmarks.


## N5e tableau construction and reuse (28 October 2026)

[N5e](physics-n5e-radau-tableau.md) adds guarded C++/FLINT integrated-basis and
collocation-matrix construction plus immutable precision/stage-keyed reuse in
the existing thread-local prepared cache. Gauss–Jacobi roots remain mpmath.
Cold preparation improves 1.22–2.83×; whole-solve results include a small regression
and gains up to 2.92× cold / 3.56× warm. Mathematica Automatic remains faster at
30 digits. See the report for measured scope, memory limits, full accuracy gates
and the 50-digit accepted comparison. Native RHS/Jacobian execution is next;
recent adaptive-order and stage-parallel low-rank methods have separate research
and conditioning/dense-error gates in the updated literature register.


## N5f native expressions (28 October 2026)

[N5f](physics-n5f-native-expressions.md) moves supported ordered real expression
tapes and batched state-Jacobian values into C++/FLINT. Automatic RHS dispatch
requires at least 32 nodes and a square or reciprocal; small/affine expressions
retain the portable evaluator. Prepared nonlinear vectors improve 4.32–5.83×,
while the measured 32-state nonlinear solve improves 1.09× and other full-solve
controls remain approximately flat. The 1024-output vector and 180-row coupled
control stay within measured memory limits. Guarded native factor preparation
remains the main coupled-system cost; stage reductions need separate validation.


## N5g block factors (28 October 2026)

[N5g](physics-n5g-block-factors.md) exposes exact dependency components and uses
native block forward substitution and pivoted diagonal-block LU. Complete
original-matrix inverse, conditioning and correction residual audits remain.
Dispatch requires at least 32 rows, at least three components, a largest block
no greater than half the rows and the structured storage budget. Two-component,
nearly irreducible and dense cases keep dense LU. Benchmarks reach 256 factor
rows and 252 coupled ODE rows; the public cap is unchanged. Irreducible stage
reductions remain the next algorithmic study. The report retains full accuracy
controls, interleaved measurements and fresh Mathematica comparisons.
