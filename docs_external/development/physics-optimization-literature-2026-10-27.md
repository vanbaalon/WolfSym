# Optimization review after physics Stages 1–8

Reviewed 27 October 2026 against commit `13bb19b`. This is a research and
measurement checkpoint, not an implementation release. Priorities are engineering
inferences from the sources, current code and recorded workloads. No new runtime
dispatch, dependency or GPU backend is enabled by this review.

## What still costs time

Use the latest follow-ups, not the first-stage measurements:

| Area | Current evidence | Interpretation |
|---|---|---|
| Ordinary exact matrix output | Stage 3 forced-list 1024 product: 226 ms versus 36 ms for Mathematica with explicit unpacking | Atom/wrapper construction remains important; a faster GEMM alone cannot fix it. Packed products and the small parameter solve already won their recorded comparisons. |
| Roots/interpolation | Native ITP, Halley, batched interpolation and MP refinement already exist | Do not propose these again as missing algorithms. Cheap interpolation now spends much of its time converting/materializing results. |
| MP dense systems | 128-state, 80-digit refinement about 16 ms versus 5.7 ms | Batch residual/update/validation and factor reuse deserve profiling before adding another solver. |
| Spectra | Dense MP order 16: 21.8 ms versus 6.1 ms | Normalization, clustering and returned-point residuals still contain Python MP loops. Keep these checks, move their execution. |
| ODEs | Machine nonlinear/complex/breakpoint examples about 4.5 times slower; 50-digit RG about 102 ms | Native integration loops and compiled coefficient recurrence are more promising than changing tolerance defaults. |
| Quadrature | 50-digit callback 4.75 ms versus 1.39 ms; cube 162 ms versus 186 ms | Rule preparation and unnecessary dimension need attention. Curvature takes seconds and remains the substantive special-function target. |

Evidence: [ordinary dot](physics-stage3-normal-performance.md),
[numerical acceleration](physics-numerical-acceleration.md),
[spectra](physics-stage6-report.md), [ODEs](physics-stage7-report.md),
[quadrature](physics-stage8-report.md). These are historical comparisons on a
shared host, not newly refreshed Mathematica timings.

## Fresh exploratory measurements

[Probe source](../../tests/benchmarks/physics_optimization_probe.py) and
[results/profile](../../tests/benchmarks/physics_optimization_probe_results.json).
The run used the frozen Stage 8 Python tree/native extension, not concurrent core
edits. The artifact records the quadrature source hash and package versions.

| Probe | Original ms | Alternative ms | What was actually measured |
|---|---:|---:|---|
| Raw tanh–sinh, 65 working digits | 3.970 | 1.404 | Fresh context versus retained rule nodes |
| Raw Gauss–Legendre, 65 working digits | 24.668 | 0.623 | Fresh context versus retained rule nodes |
| Public 50-digit callback | 4.713 | 24.928 | Current tanh–sinh versus current Gauss–Legendre, both losing node reuse |
| Gaussian cube, machine precision | 143.006 | 0.590 | Public cubature versus three public 1D integrals and a product |
| Dense exponential applied to vector, n=8 | 0.0076 | 0.0555 | SciPy full exponential versus action |
| Same, n=32 | 0.0208 | 0.0616 | Action still loses |
| Same, n=128 | 0.2219 | 0.0876 | Action wins in this example |
| Same, n=512 | 5.8105 | 0.4659 | Action wins in this example |

Quadrature samples vary `a=1,2,3` in exp(−a*x²), preventing answer-cache reuse.
The primitive reuse probe is serial; it does not establish a safe production
shared-context policy. Analytic reference errors are below 1e-40. The cube has an
independent analytic check; its factorization was supplied manually, not detected
by existing code. Exponential probes use three distinct times and a known sine
eigenbasis; they include neither the public ODE wrapper nor a new Mathematica run.
Only three timings per exponential variant were collected, so they establish a
candidate crossover, not a reliable dispatch threshold. The current finite ODE
lift is capped at 48 monomials; sizes 128/512 motivate a future action API, not an
immediate claim about that lift.

The ten-call callback profile spends about half its instrumented cumulative time
in mpmath `get_nodes`. Profiling changes timings; use the unprofiled medians above
for costs. Merely switching the default to Gauss–Legendre would currently regress
this workload badly.

## Recommended implementation order

### 1. Preserve quadrature rules and integrate existing representations

Johansson and Mezzarobba (2018),
[Fast and rigorous arbitrary-precision computation of Gauss–Legendre quadrature nodes and weights](https://arxiv.org/abs/1802.03948),
provide efficient arbitrary-precision rule construction with enclosures. The
algorithm is implemented in Arb. [mpmath 1.3.0's implementation](https://github.com/mpmath/mpmath/blob/1.3.0/mpmath/calculus/quadrature.py)
already caches nodes within a context; our new context per public integration
discards that work.

Experiment: a bounded immutable cache of canonical nodes/weights keyed by backend,
precision, rule and degree, with per-call mutable scratch. Include interval and
orientation if caching mapped rules. Do not share a mutable precision context
between nested calls or threads, and do not cache integrand answers across calls.
Measure conversion of cached values into the active context, not just node lookup.
Keep tanh–sinh for endpoint-singular cases; select Gauss–Legendre only where its
smoothness assumptions and measured costs make it appropriate. Rigorous nodes
alone do not certify a point-callback integral.

Also integrate linear/Hermite interpolants and polynomial ODE dense segments by
their polynomial moments. For a local polynomial sum c_k*(t−t0)^k, integrate each
term as c_k*[(b−t0)^(k+1)−(a−t0)^(k+1)]/(k+1). This is classical algebra, not a new
paper algorithm. Preserve interpolation/source uncertainty and rounding error;
an exact integral of the approximation is not an exact integral of the physical
solution. General nonlinear functions of an interpolant still need quadrature.

Targets: `numerics/quadrature.py`, `interpolation.py`, `ode.py`. Acceptance:
15/30/50/80 digits, endpoint singularities, alternating precision, reentrancy,
complex/vector data, discontinuities, cancellation, and bounded cache memory.

### 2. Exact separability first; low-rank approximation only when declared

The cube benchmark is exactly separable on its rectangular domain. Detect
independent variable groups before generic cubature, including exp of a sum where
the identity is valid. Prove structural separation; restrict initial dispatch to
finite supported domains with justified integrability. Variable-bound domains,
coupled terms and conditionally convergent products must not take this path.
Propagate product error, e.g. prod(|v_i|+e_i)−prod(|v_i|), plus arithmetic rounding.

For genuinely coupled smooth functions, Townsend and Trefethen (2013),
[An Extension of Chebfun to Two Dimensions](https://doi.org/10.1137/130908002),
uses low-rank function approximation to make integration and other operations
cheap. The [authors' guide](https://www.chebfun.org/docs/guide/guide12.html)
explains adaptive construction. Proposed application: the mapped cosmology square
and repeated parameter sweeps. Charge approximation setup and off-grid validation;
smoothness does not guarantee small rank. Approximation error needs its own field
and cannot be relabelled a certified quadrature error. Start with exact
separability; low-rank surrogates are a later, explicit approximate feature.

### 3. Compile the Taylor recurrence and batch ODE observables

Biscani and Izzo (2021),
[Revisiting high-order Taylor methods for astrodynamics and celestial mechanics](https://arxiv.org/abs/2105.00800),
demonstrates expression decomposition, JIT-generated integration and SIMD batches.
We already implement Taylor recurrences; the missing optimization is their native
execution. `ode_taylor.py` currently loops in Python over degree, DAG nodes and
convolution terms. First reuse the existing native numeric-program infrastructure
and contiguous MP storage. LLVM is an optional later experiment, not a necessary
new dependency. Retain compact loops for large DAGs and compare compilation/setup
costs as well as repeated solves. Arbitrary Python callbacks require a fallback.

Their [2022 event-detection work](https://arxiv.org/abs/2204.09948) uses polynomial
root finding with Taylor methods. It also addresses a useful existing limitation:
endpoint sign tests can miss tangencies or multiple crossings. An event-polynomial
prototype must account for truncation and avoid calling polynomial roots certified
roots of the original event without an error enclosure.

Targets: RG-20, nonclosed nonlinear systems, complex systems, breakpoint/event
cases and 64/256-state callbacks. Preserve independent dense defects, restart
semantics and work counters; do not trade these away for a favorable timing.

### 4. Exponential actions with size and precision dispatch

Al-Mohy and Higham (2011),
[Computing the Action of the Matrix Exponential, with an Application to Exponential Integrators](https://eprints.maths.manchester.ac.uk/1591/),
computes exp(t*A)*B without constructing the full exponential, including sequences
of times. [SciPy expm_multiply](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.expm_multiply.html)
is a practical machine-precision baseline. Our `_Exponential.__call__` forms the
full matrix before multiplying one vector. Keep the tiny dense route where it
wins; add prepared multi-time actions for suitable larger/sparse systems.
Do not silently route arbitrary precision through SciPy doubles.

Massei and Robol (2025, revised March 2026),
[Error formulas for block rational Krylov approximations of matrix functions](https://arxiv.org/abs/2504.05151),
is a newer follow-up for block actions with error evidence. Its bounds require
spectral information; the numerical experiments focus on normal/Hermitian
matrices. A maximum sampled on a spectral grid is an estimate, not automatically
a rigorous supremum. Start with Hermitian/normal sparse physics operators;
retain explicit uncertainty and fallback for highly nonnormal problems.

### 5. Levin integration for oscillatory special-function observables

Iserles and Maierhofer (2024, revised 2025),
[An accelerated Levin–Clenshaw–Curtis method](https://arxiv.org/abs/2404.11448),
uses banded Chebyshev operators and fast transforms. Its near O(n log n) cost has
additional dependence on oscillator dimension and coefficient degree. It includes
Bessel weights, but requires rational oscillator coefficients without poles on
the interval; stationary-point extensions are future work in that paper.

Chen, Serkh and Bremer (2024),
[On the adaptive Levin method](https://arxiv.org/abs/2211.13400),
analyzes a different adaptive Chebyshev/truncated-SVD formulation, including
low frequencies and stationary points. Do not transfer those guarantees to an
unmodified fast banded implementation.

Proposed Curvature experiment: regularize [0,epsilon] separately, then use Levin
on finite nonsingular segments and keep the existing explicit tail bound. Bessel
product systems inherit 1/t singular coefficients at zero. Solving a separate
collocation problem for every coefficient pair could cost more than the current
shared Bessel recurrence. First batch coefficient contractions/cutoffs, then test
grouped oscillator systems. Compare g=2 and larger g, cutoffs 32/64/100/120 and
30/50/80 digits. The exponentially decaying envelope may make ordinary quadrature
competitive at small g. No speedup is assumed and series truncation stays separate.

### 6. Native spectrum validation; keep the existing arithmetic contracts

Move MP normalization and the block residual A*V−V*Lambda to native batches.
Validate the rounded vectors actually returned to the user. For Hermitian
clusters retain reorthogonalization and basis-independent subspace tests;
for nonnormal matrices retain the distinction between residual and forward error.
This is implementation work around the existing algorithms, not a new eigenmethod.
Benchmark n=8/16/32/64 at 50/80 digits and dense machine n=128/512/1024,
separating conversion, eigensolve, validation and materialization.

### 7. Exact algebra and hardware: extend only the unfinished parts

Mangan's [FiniteFieldSolve](https://arxiv.org/abs/2311.01671) (published 2024)
motivates prime-specialized solving. Our dot kernels already use specialized
primes/residue planes; redoing that is not a new improvement. Remaining work is
reusing verified elimination structure across primes/specializations for larger
parameter systems, with exact residual checks and unlucky-prime fallback.

Kouya's [Ozaki Scheme II on CPUs](https://arxiv.org/abs/2609.27831) (2026 preprint)
supports shape/precision-dependent residue GEMM selection. Its Intel AMX and
Arm SVE2-i8mm targets are not an Apple Metal implementation. Abdelfattah et al.'s
[integer-arithmetic GEMM analysis](https://arxiv.org/abs/2506.11277) (2025, revised
May 2026) identifies scaling-sensitive accuracy and slice-cost tradeoffs. A
floating-point error analysis is not an exact-rational or Arb-enclosure contract.
These sources were already shortlisted in the [earlier matrix review](linear-algebra-research-2026-10-26.md).

Keep WolfNum experiments restricted to explicitly supported resident buffers,
with setup, transfers, synchronization and final output charged. Test chains and
multiple RHS, not just buffer-only GEMM. For ordinary Expr output, first reprofile
interning/allocation/wrappers on the current core; its concurrent changes make an
old materialization profile insufficient. Do not silently replace normal lists
with another compact type to meet a timing target.

## Acceptance protocol for the follow-up commits

1. Implement node reuse and representation integration; then exact separability.
   Both have direct local evidence and limited semantic scope.
2. Implement native Taylor execution and batched spectrum checks independently.
3. Add exponential actions only after a crossover sweep; benchmark cold preparation,
   warm varying inputs and repeated observations separately.
4. Prototype Levin and approximate low-rank cubature behind explicit methods.
5. Revisit resident GPU/modular solves only with representative large workflows.

Every runtime follow-up gets fresh matched Mathematica timings through an existing
Wolfbook kernel, equal precision/accuracy targets, independent accuracy/residual
checks, retained failed attempts, updated credits and its own commit. Test near
singular/clustered/nonnormal/oscillatory cases as appropriate. The literature's
speedups and these primitive probes are not substitutes for those acceptance gates.
