# D1: multiprecision stiff-method study

27 October 2026. Implements the **D1 / R3b.1 research packet**, following R3a.
The production `solve_ivp` API is unchanged: requesting MP `Radau` still raises
an explicit unsupported-domain error. This study selects **high-order Radau IIA
collocation for the next bounded production experiment**, not a general stiff
solver release or an automatic dispatch change.

## What was implemented

The original research code in
[`physics_r3b_methods.py`](../../tests/benchmarks/physics_r3b_methods.py) provides:

- Alexander's three-stage, order-three SDIRK baseline; its diagonal coefficient
  is computed as the appropriate root of an exact cubic at working precision.
- Kennedy–Carpenter ARK4(3)6L[2]SA's six-stage implicit ESDIRK component, order four,
  from exact rational coefficients. The embedded estimator and explicit IMEX
  component are not implemented. All eight classical order conditions through
  order four are checked at 30 and 80 requested digits.
- Three-, five- and nine-stage Radau IIA collocation. Nodes are computed using
  MP Gauss–Jacobi quadrature; integrated Lagrange bases generate coefficients
  and dense output. Only the five- and nine-stage methods enter timing curves;
  the three-stage method is an additional independent regression control.
- Bounded simplified Newton with a Jacobian frozen at each step's initial state,
  pivoted MP LU, and scaled residual checks on every linear correction and every
  accepted nonlinear stage solve. A failed iteration limit terminates the case.
  Factors are shared within the unchanged step matrix only, never across a
  changed step, Jacobian or precision. Diagonal fixtures explicitly use separate
  stage blocks; the coupled fixture uses the full block system.
- Cubic Hermite dense output for the DIRK candidates and collocation dense output
  for Radau, both with analytic vector derivatives. Differentiating the vector
  once avoids quadratic validation work from separately reevaluating every
  component's polynomial. Independent numerical derivative tests check this.

All arithmetic uses `mpmath` at requested digits plus 15 guard digits. No binary64
coefficient table is widened and described as arbitrary precision. This is a
fixed-mesh work/precision experiment: there is no adaptive estimator, step retry,
production event integration, DAE handling or verified global error bound.
The prototype streams one dense step at a time; it does not retain an entire
public solution object. Its memory and construction costs therefore do not
establish production `ODESolution` performance.
`rejected_steps=0` means no adaptive rejection policy exists, not that one was
successful. Counts include Newton iterations, failures, stages, RHS/Jacobian
calls, LU factorizations and reuse. The RG numerical Jacobian's internal RHS
calls and validation calls are reported separately.

## Frozen fixtures and evidence

The refreshed [audit](../../tests/benchmarks/physics_r3b_gap_audit.json) verifies
all 100 notebook hashes and 100 held-extraction hashes against the original
census, covering 84 papers. It checks the 13 original authored probes:
**six pass bounded result checks, six are still rejected, and one deliberately
has different semantics**. Default interpolation still returns the linear
midpoint 0.5 instead of Mathematica's polynomial convention. Passing a probe
never establishes that the whole source notebook executes. The old receipts
and original audit are preserved; `--evidence-root` permits a read-only archive
outside the implementation checkout.

Let `phi(t)=1/(1+t)`, `e=y-phi`, and alternate `lambda=1,K` across states.
The controlled equations are:

| Fixture | Equation and independent control | Scope |
|---|---|---|
| Slow manifold | `y'=-phi^2-lambda*e-e^2`, `y(0)=1`; exact `y=phi` | Stiff nonautonomous order-reduction control on [0,1] |
| Gamma | Replace `e^2` with `loggamma(2+e)`; exact `y=phi` | Nonlinear callback with no implemented finite polynomial lift; no theorem excluding every possible lift is claimed |
| Transient | First equation, `y(0)=2`; exact `phi+lambda*exp(-lambda*t)/(lambda+1-exp(-lambda*t))` | Initial-layer window [0,10/K], not the entire later slow trajectory |
| Coupled | Transform the two-state slow system by `P=[[1,1],[1,-1]]` | Exercises a full coupled Jacobian/block solve; not a dense 100-state problem |
| Nonstiff | Slow fixture with `K=1` | Baseline overhead and classical convergence control |
| RG | Evolve normalized `yt,yb`; freeze the other 18 states at one | Short backward UV reduction, described below |

`K` is a declared stiffness parameter. For the quadratic slow manifold the
Jacobian eigenvalues on the exact trajectory are `-1,-K`; other fixtures have
state-dependent corrections. A parameter is not a general measured spectral
stiffness ratio or a conditioning certificate. Errors are measured in the
original represented state coordinates, including the coupled transformation.

The RG control reuses the reviewed Stage 7 transcription of Eichhorn,
Gyftopoulos & Held, *Quark and lepton mixing in the asymptotically safe Standard
Model*, [arXiv:2507.18304](https://arxiv.org/abs/2507.18304).
The archived source is `2507.18304/RG-flow-Integration_v2.nb`, SHA-256
`9c760e30815493122e8db4e694bc9ff7d41f3dc44c35a7e3db554be8ce530886`.
Only `yt,yb` evolve; other normalized couplings are fixed to their initial values,
`gy` is fixed at its UV value and `g2=g3=0`. Integrate from 0 to -0.1, with the
already-true original stop predicate disabled explicitly. No downloaded source
is evaluated. This is neither full RG/Higgs evolution nor evidence of stiffness
in that particular short reduction. Independent authored Mathematica results
at 45 and 65 working digits validate the endpoint.

## Experiments and decision

[Round 1](../../tests/benchmarks/physics_r3b_round1.json) compares SDIRK3,
ESDIRK4 and Radau5 on 8/16/32 steps. [Round 2](../../tests/benchmarks/physics_r3b_round2.json)
raises Radau to nine stages and tests 32/128/512 steps. All eight two-state stiff
fixture/parameter combinations meet the proposed `1e-20` scaled mesh **and**
off-mesh error threshold in Round 2. A good endpoint alone cannot pass the gate.
Errors are sampled at every mesh endpoint and at one-third/two-thirds of every
step; these are empirical checks, not bounds over the whole continuous domain.
Original-equation defects of the dense polynomial are also measured and can be
larger than solution errors; they are not silently treated as global error bounds.

The successful smoke gate enables the [27-case scale sweep](../../tests/benchmarks/physics_r3b_scale.json):
2/20/100 states, 30/50/80 requested digits and `K=1e2/1e5/1e8`, with Radau9 and
32 fixed steps. This tests **diagonal systems**. It is not evidence that a dense
900-by-900 stage matrix is affordable. At fixed work, higher arithmetic precision
does not remove the roughly `1e-21` discretization error; the proposed `1e-35`
and `1e-60` higher-precision targets remain unmet. No nominal digit count is
reported as achieved solution accuracy.

For the two-state slow manifold with `K=100`, 30 requested digits and 32 steps:

| Method | Maximum scaled mesh error | Maximum scaled off-mesh error | Step construction, seconds |
|---|---:|---:|---:|
| SDIRK3 | 1.31e-5 | 1.57e-5 | 0.053 |
| ESDIRK4 + Hermite | 8.02e-8 | 7.53e-8 | 0.074 |
| Radau5 | 2.08e-14 | 4.91e-13 | 0.115 |
| Radau9 | 2.75e-26 | 1.45e-21 | 0.308 |

These are single illustrative measurements at equal steps, not equal achieved
accuracy or production timings. Radau5/9 have classical endpoint orders 9/17;
the degree-5/9 dense polynomial is less accurate between nodes, and stiffness
can further reduce observed order. Newton tolerances in this study are deliberately
near working precision; an adaptive solver should budget nonlinear solve error
against local truncation error rather than oversolving inexpensive low-order steps.

The method choice is therefore bounded: Radau's high order and collocation
extension justify the next production experiment for moderate-size MP systems;
SDIRK3 and this ESDIRK4/Hermite combination are not selected for high-accuracy
physics output. This does not reject every DIRK implementation, continuous
extension or extrapolation method. The modern alternatives in the literature
ledger remain candidates, particularly variable-order implicit extrapolation.

All **143 main prototype cases** completed (87 first-round, 29 second-round and 27
scale cases). Nine scale cases meet their proposed targets: all nine 30-digit
settings. The 18 higher-precision settings complete but miss their tighter
accuracy targets. Prototype peak RSS is **91.2 MiB** including the RG import;
the 100-state scale sweep peaks at **37.5 MiB**. These are streaming research
measurements, not full-solution memory guarantees.

The two-state RG endpoint discrepancy against the 65-digit Mathematica control
is below `2.4e-44` for Radau5/9; the 45-to-65-digit reference change is `2.32e-38`.
These are numerical agreement/refinement checks, not certified error bounds.
The existing Taylor control is highly accurate on its supported quadratic
fixture, but the slow-manifold solve rises from about 0.056 s at `K=100` to
35.45 s at `K=100000`. Different achieved errors and output contracts prevent
turning that observation into a fair solver speed ratio.

A [short repeat control](../../tests/benchmarks/physics_r3b_repeats.json) adds
eight first/warm-process runs, rebuilding context and coefficients each time.
These separate import/process warm-up from the cold subprocess measurements.

The [computed summary](../../tests/benchmarks/physics_r3b_summary.json) contains
selected passing curve points, RG discrepancies, memory and reference timings.
The [existing-backend controls](../../tests/benchmarks/physics_r3b_native_controls.json)
record machine Radau/BDF and MP Taylor separately; machine accuracy is not
compared as though it were 30-digit accuracy.

## Mathematica and timing interpretation

The authored [Wolfbook notebook](../../tests/benchmarks/physics_r3b_methods.wb)
runs independent analytic controls in the existing Mathematica 15.0.1 kernel.
Both [Automatic](../../tests/benchmarks/physics_r3b_mathematica.json) and explicit
[StiffnessSwitching](../../tests/benchmarks/physics_r3b_mathematica_stiff.json)
are recorded. The scripts verify each interpolating function's domain before
sampling: partial solves are **incomplete**, never successful extrapolations.
The [RG control](../../tests/benchmarks/physics_r3b_rg_mathematica.json) refines
working precision from 45 to 65 digits.

This is a method-selection comparison, **not a claim to beat Mathematica**.
Python records coefficient preparation, step construction, dense sample cost,
validation-inclusive solve time and cold subprocess time separately. Mathematica
Automatic records three repetitions including analytic sample validation; the
supplementary StiffnessSwitching control records one bounded attempt per case. Python also
checks dense-equation defects, and the sampling grids differ across step counts.
Single Python timings on a shared workstation are exploratory; ratios between
these totals would not establish an end-to-end speed advantage. D2 must compare
repeated complete solves at matched achieved error and identical output queries.

Runs use Apple M5 Max, 128 GiB RAM, Python 3.14.6 and mpmath 1.3.0. Study artifacts
record implementation hashes, native binary hash where used and the source-base
HEAD; the scale receipt also retains a reversible, metadata-only driver patch
(native backend label and portable hardware reporting), without changing its
as-measured hashes or numerical results; the final documentation commit naturally postdates that recorded HEAD.
Prototype child processes request numerical-library thread limits of one; this
is not a claim of an exclusive host or control over every reference backend. Each Python case has a
60-second internal deadline plus a five-second subprocess teardown allowance;
Mathematica Automatic and RG use 60-second time constraints; the supplementary
StiffnessSwitching control uses 15 seconds per case. Peak RSS is measured, **not portably
hard-limited on macOS**. No 10-minute/4-GiB expansion was needed. Julia/SciML was
not installed or benchmarked; GPU/wolfnum acceleration is not used for MP LU.
No hardware-float acceleration is mislabeled as a multiprecision backend.

## Next implementation contract

D1's decision is delivered; **D2 / R3b.2 remains open**:

1. Add a private adaptive Radau experiment with independently checked error
   estimates for both state and dense output. Tune step/order using the 30/50/80
   achieved-error gates; preserve hard work limits and partial-domain reporting.
2. Bound Newton refresh/retry policies and expose all counters. Evaluate block
   transforms or structure-aware solves before attempting large dense systems.
   Reuse factors only under a tested unchanged/modified-Newton contract.
3. Integrate the production `ODESolution` domain and event contracts. Preserve
   explicit fallback metadata; collocation interpolation is not automatically
   an all-roots event detector. No default method switching yet.
4. Validate perturbed/non-manufactured stiff trajectories and the larger source
   reduction, with independent reference refinement, memory limits and repeated
   matched-output Mathematica comparisons. Full Higgs flow, event resets, DAEs,
   GPU MP arithmetic and production 100-state dense performance are not delivered.

## Validation

**107 tests pass**, including 28 new study tests and the existing ODE,
formulation and event suites. New checks cover exact MP order conditions,
quadrature moments, stiff stability limits, convergence, diagonal/full-block
agreement, independently differentiated fixture oracles and Jacobians, backward
dense output, pivoting, stale/corrupt factor residual rejection, Newton failure
bounds and vector dense derivatives. All 12 existing-backend control cases
complete. Mathematica Automatic completes 18/27 attempts; three high-parameter
fixtures hit its step cap on all repeats. The supplementary StiffnessSwitching
control completes six of nine bounded attempts and times out on the same three
high-parameter fixtures. These results describe the recorded settings, not an
inability of Mathematica to solve those systems with other methods/options.

## Reproduce

With the tested WolfSymb native module and numerical dependencies available:

```sh
PYTHONPATH=python python tools/audit_numerics_round2.py --evidence-root /path/to/archive-checkout --output /tmp/r3b-audit.json
PYTHONPATH=python python -m pytest -q tests/unit/test_physics_r3b_methods.py
PYTHONPATH=python python tests/benchmarks/physics_r3b_study.py --round 1 --output /tmp/r3b-round1.json
PYTHONPATH=python python tests/benchmarks/physics_r3b_study.py --round 2 --output /tmp/r3b-round2.json
PYTHONPATH=python python tests/benchmarks/physics_r3b_controls.py --gate /tmp/r3b-round2.json --output /tmp/r3b-scale.json
PYTHONPATH=python python tests/benchmarks/physics_r3b_controls.py --output /tmp/r3b-native.json
```

Run the `.wl` controls through Wolfbook's existing kernel, sequentially with the
Python benchmarks. `physics_r3b_report.py` summarizes the committed artifact
filenames; it performs no fresh timing. See the
[credit ledger](numerical-methods-credits.md#d1-mp-stiff-method-study-27-october-2026)
for mathematical and software attribution.


D2 follow-through (27 October 2026): the [bounded production Radau report](physics-r3b-adaptive.md)
records the subsequent opt-in backend, full-solution benchmarks, accuracy checks
and remaining limits. The D1 measurements and decision above remain historical;
streamed prototype timings are not substituted for D2 retained-solution timings.
