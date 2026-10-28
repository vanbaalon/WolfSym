# N5d: native Radau stage and dense kernels

28 October 2026. Frozen parent: `9ee8d2d4a48566ab2ba73a19951f87a370b3f744`.
This follows N5c's native LU with C++ stage residuals, scales, correction norms and
updates, plus native Radau dense coefficients, values and first derivatives.
The public API, Newton/adaptive decisions and numerical method are unchanged.

## Arithmetic and ownership

`bindings/numeric_radau.hpp` prepares an `ArfRadauPlan` from the represented
collocation matrix and polynomial bases. Each native stage object retains its
initial state, current iterates and reusable working arrays across Newton
iterations. It keeps its plan alive without retaining the Python engine. Dense
objects independently own their polynomial coefficients; they do not retain the
stage buffers, RHS samples or plan.

Operations follow the portable order and context bit precision: each product is
rounded before the sum, the sum is rounded once, and subsequent multiply/add/subtract
operations are rounded separately. Scales, ratios and correction updates follow
the same rule. Dense coefficients use the original basis sum; values and derivatives
use the original Horner order, including coefficient multiplication by derivative
order and division by the step size. No fused operation silently changes rounding.
These use FLINT **arf**, rather than nfloat: preserving the existing represented
operations is the purpose of this packet. It introduces no new collocation scheme.

Native sums are limited to canonical product-exponent spreads at most twice the
context bit precision. Inspection of mpmath 1.3.0's `mpf_sum` shows that larger
spreads can discard terms; the adapter falls back rather than replacing that
behavior with a different result. Exact comparisons cover the supported region,
and a dedicated test exercises the extreme-spread rejection.

Python keeps the callback-facing iterates. If native residual/update arithmetic
fails, the current Python iterate is still intact and the same step continues
portably. Corrections are committed to native state only after their output has
been prepared. A native failure does not restart the entire integration or accept
an unchecked stage. Existing N5c correction residual checks and Radau acceptance
criteria continue to apply. Cancellation/deadline exceptions propagate.

Dense coefficients normally stay native. The private `_coefficients` property
exports them lazily for auditing or fallback. Export preserves their original
represented precision even if the context has changed; evaluation then uses the
current context portably. Explicit export makes a Python copy and can therefore
increase retained memory. This does not add a public compressed-expression type.

## Bounds and diagnostics

- Native plans accept 3..41 stages and 54..4000 context bits, on supported rebuilt
  CPython 3.13+, little-endian 64-bit extensions. Old extensions use Python.
- Stage/dense adapters accept at most 1,024 states and apply conservative 64-MiB
  per-object storage estimates. These estimates exclude Python input/output
  objects, the plan and other objects; they are not process-RSS guarantees.
- Finite input magnitudes are restricted to zero or `[2**(-1000000),2**1000000]`.
  Dyadic transport retains its 4096-bit mantissa bound. Unsupported ranges/layouts,
  nonfinite points, storage excess or summation spreads trigger fallback internally.
- The public **256-row coupled LU limit is unchanged**. The large-stage benchmark
  exercises buffer arithmetic, not a newly supported 1,024-state coupled solve.
  Existing diagonal block handling and the one-million retained-coefficient cap
  remain in force. No global cache is added.
- `native_stage_evaluations` counts completed native residual calls,
  `native_stage_updates` counts completed correction/update calls,
  `native_dense_preparations` counts native dense objects, and
  `native_stage_fallbacks` counts attempted plan/stage/dense failures.
  Deliberate old-extension/changed-precision dispatch is not a failed attempt.

## Reproducible comparisons

[Python driver](../../tests/benchmarks/physics_n5d_radau.py),
[Python receipt](../../tests/benchmarks/physics_n5d_results.json),
[Wolfram driver](../../tests/benchmarks/physics_n5d_radau.wl), and
[Wolfram receipt](../../tests/benchmarks/physics_n5d_mathematica_qualified.json).
The frozen parent class is extracted verbatim and uses the same rebuilt extension's
unchanged N5c LU. It never calls the new stage/dense adapters.

The stage benchmark includes native plan preparation where applicable, three
residual/correction/update iterations, dense preparation and all state values for
32 value queries plus 32 derivative queries. Tableau generation and digest auditing
are outside timing. The portable reference uses the original represented formulas.
SHA-256 digests of all final residuals, updated states, coefficients, dense outputs
and norms match exactly between variants in every measured case. These are
regression oracles; the full IVP benchmark additionally uses an analytic solution.

The full workflow includes symbolic preparation, complete integration and 64
full-state public outputs for the coupled system `y0'=-20*y0`,
`yi'=-20*yi+y(i-1)`, with initial values one. All values are independently checked
against `exp(-20*t)*sum(t**j/j!,j=0..i)` with 50 extra digits. The domain is
`[0,1/20]`, except the **200-digit control uses `[0,1/10**6]`** to keep it within
the resource budget. It is not evidence for long-interval 200-digit stiff solves.
Both Python local tolerances are `10**(-digits+8)`; the common absolute sample
error gate is `10**(-digits+6)`.

Mathematica uses `NDSolveValue`, WorkingPrecision `digits+max(25,stages+12)`,
AccuracyGoal/PrecisionGoal `digits-4`, InterpolationOrder All and MaxSteps 10000.
These stricter goals follow N5c's accuracy qualification; same-tolerance failures
remain in the [N5c receipt](../../tests/benchmarks/physics_n5c_mathematica.json).
Automatic and Extrapolation/LinearlyImplicitEuler are separate configurations.
Endpoint coverage allows only a working-precision rounding tolerance at the
rational right endpoint. Public output types and algorithms differ; notebook
rendering is not timed. Failed/limited runs are retained and never used for ratios.

One warm-up precedes three repetitions for cases with at most 136 stage-state
entries; larger kernel cases have one measured repetition. Python cases run
sequentially under 60-second/512-MiB RSS watchdogs. Mathematica reuses the existing
kernel with 15-second/512-MiB additional-allocation limits per run and a bounded
outer call. Its constraint is not total kernel RSS. Shared-machine activity makes
wall times descriptive; Python CPU times are included for context.

**All 22 Python cases passed**, including every full-output accuracy gate and
every paired stage-output digest. Peak reported process RSS was **208.8 MiB**.

| States | Arithmetic digits | Stages | Parent stage s | Native stage s | Wall speedup | CPU speedup |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 30 | 3 | 0.00064 | 0.00044 | 1.47x | 1.47x |
| 4 | 50 | 17 | 0.01276 | 0.00415 | 3.07x | 7.01x |
| 128 | 50 | 17 | 0.71579 | 0.04310 | 16.61x | 10.81x |
| 128 | 200 | 41 | 2.83562 | 0.23743 | 11.94x | 10.64x |
| 1024 | 200 | 41 | 23.88353 | 2.78605 | 8.57x | 11.12x |

| States | Digits | Stages | Parent full s | Native full s | Wall speedup | CPU speedup | Mathematica Automatic s | Mathematica stiff extrapolation s |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 30 | 9 | 0.09911 | 0.07439 | 1.33x | 1.75x | 0.00961 | 0.05017 |
| 4 | 30 | 17 | 0.28485 | 0.13611 | 2.09x | 1.60x | 0.01609 | 0.10317 |
| 8 | 30 | 17 | 0.54580 | 0.39743 | 1.37x | 1.27x | 0.04056 | 0.18009 |
| 2 | 50 | 17 | 0.23139 | 0.12919 | 1.79x | 1.73x | failed/limited | 0.71745 |
| 2 | 100 | 33 | 1.27782 | 0.97925 | 1.30x | 1.44x | failed/limited | failed/limited |
| 2 | 200 | 41 | 1.63114 | 1.04856 | 1.56x | 1.17x | failed/limited | failed/limited |

Complete solves improved by **1.30–2.09x** over N5c in this sweep. The larger
kernel gains do not translate directly to full-solver gains because tableau
construction, callbacks, LU and public output still take time. Mathematica remains
faster on accepted 30-digit controls. The 50-digit native workflow is about **5.6x**
faster than accepted stiff extrapolation; Automatic failed there. Seven of twelve
Mathematica configurations passed. Failed/limited high-precision configurations
do not support a speed ratio.

Native SHA-256: `0573a0c123469c92ff379395e58592b81ca83271a634902109d18117df40638f`.

## Validation and deployment

**348 regression tests passed**, including 24 new stage/dense tests. They cover
entry-for-entry residuals, scales through their norm results, correction updates,
coefficient arrays, values and derivatives at 30/50/100/200 digits and 3/9/17/41
stages; late residual/correction failure after a completed iteration; lazy export;
changed-precision evaluation; plan/stage/dense lifetime; exponent-spread rejection;
malformed layouts, nonfinite/range/storage limits; cancellation and deadlines;
old-extension behavior; complete forward/backward solves and terminal time events.
A hot-path test forbids Python residual/scale helpers, `fsum` and `polyval` after
preparation while the native solve and dense queries still succeed.

The broader suite covers N5c LU, nonlinear/stage-dependent Newton, ODEs, events,
formulations, sensitivities, dense interpolation, Taylor kernels, observables,
acceleration, BVPs and continuation. Tests ran sequentially per file under
60-second/512-MiB limits; peak observed RSS was about **173 MiB**. Generated
`solve_ivp` examples passed; only its details field changed in runtime help.

The isolated release build uses two compiler workers outside Dropbox. The shared
binary is not overwritten while other agents have native changes in flight.
A coordinated native rebuild is required to activate the path there; older
extensions retain the tested portable behavior. No new dependency, GPU backend,
Wolfbook release, or Wolfram kernel creation/restart/stop is part of this packet.

## Credits and remaining Python work

Fredrik Johansson and the FLINT contributors supply
[arf and arf_sum](https://flintlib.org/doc/arf.html); tested headers/library are
FLINT 3.6.0. The [mpmath 1.3.0 implementation](https://github.com/mpmath/mpmath/blob/1.3.0/mpmath/libmp/libmpf.py)
informs the summation compatibility gate. Butcher/Radau and mpmath quadrature
credits from D2, CPython/mpmath/nanobind dyadic transport credits from N5a, and
N5c LU credits continue to apply. No upstream implementation source is copied or
newly vendored. This is an authored adapter to existing arithmetic and methods,
not a new summation algorithm or certified ODE error bound. See the
[credit ledger](numerical-methods-credits.md#n5d-native-radau-stage-and-dense-arithmetic-28-october-2026).

Python still constructs the tableau, evaluates RHS/Jacobian callbacks, converts
callback-facing state/correction arrays, coordinates Newton and adaptive steps,
and formats public results. N5d does not move an entire Newton trial behind one
native call, nor add structured stage transformations.

A follow-up profile of the four-state, 30-digit public fixture took 0.178 profiled
seconds: tableau generation accounted for 0.067 s, factor calls 0.035 s, RHS calls
0.025 s and all stage-step calls 0.090 s cumulatively. These overlap and should not
be added. Profiling overhead and shared-machine load make this diagnostic evidence,
not another before/after speed claim. Tableau setup and callback/boundary costs
are now useful next targets.

Next qualify a bounded precision/stage-keyed tableau cache or native coefficient
generator, and native RHS/Jacobian execution for supported symbolic graphs. Then
combine a complete Newton trial with persistent native factors/stage buffers,
retaining explicit callback boundaries, cooperative cancellation and trial-level
live diagnostics. Keep graph blocks and stage transformations as separately
validated changes. Each packet needs accuracy gates, full-output comparisons,
updated credits and its own commit.


## Follow-up

[N5e](physics-n5e-radau-tableau.md) moves integrated-basis and matrix construction
to guarded native arithmetic and caches immutable completed tableaux within the
existing prepared-cache budget. Gauss–Jacobi nodes and solver orchestration remain
Python. Its coefficients use different rounding, qualified by independent moment
and full-solution checks; N5d operation-order claims still concern stage/dense
arithmetic for supplied represented coefficients.
