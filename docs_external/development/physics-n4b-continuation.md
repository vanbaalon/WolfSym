# N4b / D4b — bounded BVP continuation through folds

28 October 2026. This extends [N4a collocation](physics-n4a-collocation.md) with
`continue_bvp` and bounded branch records. It delivers the one-parameter real
machine numerical continuation packet. A BVP live explorer, MP collocation,
branch switching and bifurcation refinement remain separate work. Wolfbook stays
independently distributed; no extension or package release is made here.

## Method and supported problem

Given two converged seeds `(parameter, BVPSolution)`, the solver follows the
family `y'=f(x,y,p)`, `B(y(a),y(b),p)=0` with one scalar free parameter `p`.
The physical state dimension and domain must agree. Seed residuals are checked
against the supplied callbacks, and seed arrays are copied before use. Reversing
the seed order reverses direction; two accepted points can restart a trace.

A normalized secant predicts the next state and parameter. The metric is

```
||dy,dp||² = theta/(n*(b-a)) * integral(sum((dy/state_scale)²))
             + (1-theta)*(dp/parameter_scale)²
```

An auxiliary integral state imposes the hyperplane perpendicular to this secant.
SciPy's collocation solver corrects the enlarged system, using optional analytic
Jacobians or finite differences. A separate four-point Gauss integral on the
union of the spline partitions checks the arclength equation. Products of cubic
splines have degree at most six there, so the integral is exact for those
polynomials up to floating-point roundoff; it is not an enclosure for the true
solution of the differential equation.

An accepted correction passes N4a boundary/interior checks, has absolute
arclength residual at most `tolerance`, and has correction norm at most
`correction_limit*step_size` (default ratio 0.5). Failed correctors halve the step.
Small accepted corrections can enlarge it; larger ones reduce it. Retried steps
start from the last accepted pair, not a failed candidate. User callback errors
propagate rather than being silently interpreted as convergence failures.

The default call requests 40 new points, starting at step 0.1 with range
1e-4..0.25. Its RHS receives a **scalar** parameter, unlike `solve_bvp`'s parameter
vector. Each retained solution excludes the auxiliary integral state but keeps
its conservative augmented residual diagnostics. `branch_id` identifies the
ordered trace; it does not establish mathematical uniqueness. `turning_intervals`
records sampled reversals of parameter direction, not certified bifurcations or
refined fold locations. No stability classification or exhaustive discovery is
claimed. See the [API guide](../reference/guide-numeric-continuation.md).

Runnable example:

```sh
python examples/bratu_continuation.py
```

It prints the Bratu trace, including both sides of the fold. It starts no workers,
servers or Wolfram kernels. A point's `solution.sample(points)` gives vectorized
physical-state output. Records are frozen, but the contained `BVPSolution` remains
mutable and owned by that result; input seed objects are not shared.

## Work, memory and failure handling

- At most 256 requested steps and 16 retries per point; diagnostics retain no
  failed dense candidate. `completed` means that the requested steps succeeded,
  not that an entire branch was enumerated.
- A global callback-batch cap includes seed audits and rejected correctors.
  Limit exits expose accepted points only, with explicit `callback_limit`,
  `storage_limit`, `minimum_step`, `retry_limit` or `degenerate_secant` reasons.
  Very early callback exhaustion may return no points. An interrupted corrector's
  unavailable iteration/node diagnostics are represented by zero.
- Retained mesh/value/spline arrays default to a 16 MiB cap, configurable up to
  64 MiB. Temporary corrector arrays are governed by N4a's slab budget and a
  maximum of 10,000 nodes. These are allocation/work gates, not a process RSS
  limit or a hard deadline. Explicit `abort_scope` requests are cooperative;
  one user callback or sparse factorization cannot be interrupted internally.
- A cache retains only two reference-mesh batches within the current correction.
  It is discarded at the next accepted step; it never caches arbitrary user RHS
  values or keeps an unbounded sequence of adaptive meshes.

## Validation

149 selected tests pass: 26 continuation tests plus the existing BVP, ODE,
sensitivity, observable and numerical-observer suites. New tests exercise
20/100/500 initial nodes, analytic and finite-difference Jacobians, both Bratu
branches and fold crossing, reversed direction, restarting from accepted points,
step rejection and retry exhaustion, callback/storage limits, cancellation,
malformed callbacks, mutation isolation and bounded cache eviction. Four API
reference pages execute their examples successfully.

The independent Bratu family is

```
u(x) = 2 log(cosh(theta/2)/cosh(theta*(x-1/2)))
lambda = 2 theta²/cosh(theta/2)²
```

The fold solves `theta*tanh(theta/2)=2`. Tests verify full physical states against
this family and check that the reported turning interval encloses its exact
midpoint amplitude. Both sides of the fold are followed in one trace from the
lower branch, rather than obtained from independent guesses.

The fixed-step benchmark refines the turning interval as follows. These are
numerical brackets, not a root-finding certificate:

| Arclength step | Retained points | Bracket for u(1/2) |
|---|---:|---:|
| 0.20 | 26 | 1.06919..1.43044 |
| 0.10 | 50 | 1.05801..1.23375 |
| 0.05 | 98 | 1.14136..1.22897 |

The exact fold amplitude is about 1.18684. Fine-step runs cover the same total
requested arclength, and all their points pass independent profile/parameter
checks.

## Performance and reference comparison

| Initial nodes | Jacobians | Median wall ms | Median CPU ms | Retained array KiB |
|---:|---|---:|---:|---:|
| 20 | Analytic | 218.2 | 66.8 | 411.4 |
| 100 | Analytic | 169.3 | 63.7 | 452.4 |
| 500 | Analytic | 301.5 | 78.7 | 1217.1 |
| 40 | Analytic | 286.1 | 65.1 | 413.5 |
| 40 | Finite differences | 168.9 | 73.8 | 413.5 |

Peak Python process RSS was **153.5 MiB**. Swap usage remained zero after the sequential tests. Wall times were noisy under concurrent system load; CPU time is recorded separately rather than treating that variation as algorithmic scaling.

The alternating cache comparison measured 70.9 ms uncached versus 63.7 ms cached median process CPU time; wall medians were 225.5 and 215.8 ms respectively. All 26 sampled profiles and callback counts were identical.

The [Python receipt](../../tests/benchmarks/physics_n4b_results.json) includes
versions, source hashes, individual timings, process CPU time, complete branch
coordinates and refinement results. Measurements include two seed solves, all
24 continuation corrections and 501-point full-state output at each of 26 points.
They use fixed step 0.2, tolerance 1e-7, five warm repetitions and single-thread
BLAS. Analytic truth checks are outside timing. They run sequentially in an
isolated checkout with an existing native binary, without a rebuild.

Profiling identified repeated reference-spline evaluation as a substantial cost.
The [alternating cache experiment](../../tests/benchmarks/physics_n4b_cache_results.json)
toggles only the two-batch cache and verifies identical profiles and callback
counts. Its script and receipt are retained. Timing spread under other active
workloads is large, so the reported cache timing is evidence for this bounded
optimization, not a guaranteed speed factor. Analytic Jacobians reduce callback
batches from 1,269 to 789 in the 40-node case; their elapsed-time benefit depends
on callback cost and system load.

The [Mathematica reference](../../tests/benchmarks/physics_n4b_mathematica.json)
uses an authored secant/arclength loop and machine `NDSolveValue` shooting for
correction, with goals 11/11. It performs the same seed pair, fixed steps and
501-point physical-state output, with independent arclength and correction checks.
Analytic checks are outside timing, and every timed run must pass. Its full-state
error is 1.06e-7, compared with about 3e-9 in the Python mesh cases. Corresponding
branch parameter values agree within 3.1e-8.

Mathematica's median is **4.898 seconds** over three warm repetitions. This is a
comparison with the supplied shooting-based reference, not a claim against every
Mathematica continuation method or an optimized dedicated continuation package.
The different correctors have different internal residual estimators. Both pass
the common 1e-6 analytic state/parameter gates. Each Wolfram run is limited to
15 seconds and 256 MiB incremental memory; the existing Wolfbook kernel was
reused. No kernel was started, restarted or stopped. An initial tool call had an
accidentally short five-second outer timeout; it produced no benchmark receipt
and is excluded from timing evidence.

## Attribution and next work

This is an original integration of established secant pseudo-arclength
continuation, not a newly invented method. The design follows Herbert B. Keller's
*Lectures on Numerical Methods in Bifurcation Problems* (1988) and the normalized
norm, secant prediction and failed-step guidance in
[Romain Veltz and BifurcationKit contributors' PALC documentation](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/).
[AUTO-07p](https://github.com/auto-07p/auto-07p) is a broader capability reference;
neither its source nor BifurcationKit's source is copied or required. The installed
SciPy solver supplies the actual collocation/Newton work through N4a. Existing
SciPy attribution remains applicable; see [credits](numerical-methods-credits.md).

Next numerical priority is N5's measured MP dense-output/preparation bottlenecks.
A live BVP/branch explorer can be a separate interface packet using the private
companion. MP collocation, multiple free parameters, certified fold refinement,
branch switching and nonlinear stability analysis require their own acceptance
work; this packet does not mark those capabilities complete.
