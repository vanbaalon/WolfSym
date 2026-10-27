# D2: bounded multiprecision stiff initial-value problems

27 October 2026. D1 selected Radau IIA after comparing MP collocation and SDIRK
prototypes. D2 adds an **opt-in real multiprecision backend** to the production
ODE interface. Automatic selection remains unchanged. This is a scoped stiff
IVP capability, not general Mathematica NDSolve parity or a global accuracy
certificate. Implementation baseline: `0ebf812`; final validation follows in a
separate commit.

```python
from fractions import Fraction
from wolfsymb import symbols, ODESystem, solve_ivp

t, u = symbols('t u')
s = solve_ivp(ODESystem([-1000*u-u*u], [u], t),
              (0, Fraction(1, 100)), [1], digits=30, method='Radau',
              rtol='1e-20', atol='1e-22')
assert s.complete
value = s(Fraction(1, 200))
print(s.backend, s.implicit_diagnostics)
```

## Implemented contract

- `method='Radau'`, `digits>15` selects `Radau MP`. Machine Radau still uses
  SciPy; `auto` still chooses verified polynomial closure or Taylor at MP.
- Exact symbolic systems or callbacks honoring `ctx` are accepted, with
  symbolic, supplied or central-difference state Jacobians. Finite-precision
  inputs are not promoted. Complex MP states/RHS are explicitly unsupported.
- `radau_stages=None` chooses `min(41,max(5,2*ceil(digits/4)+1))`; explicit
  integers 3..41 are accepted. Arithmetic precision is
  `digits+max(25,stages+12)`. Endpoint classical order is `2*stages-1`;
  dense polynomial degree is `stages`, not the endpoint order.
- Each trial compares one full step with two half steps at six dense sample
  points. Unscaled differences, with no Richardson divisor, must fit the
  absolute/relative control. Only the two finer dense intervals are retained.
  Independent dense oracle/defect checks validate the measured fixtures.
- Frozen-Jacobian Newton uses an initial Jacobian for at most eight trials,
  refreshes a representative stage after four corrections, and switches to
  stage-dependent Newton if observed contraction predicts failure. Every
  accepted stage set passes scaled residual **and** correction checks.
- LU keys include exact represented matrix data, step size, precision, stages,
  structure and frozen/stage-dependent mode. Four cached factors bound memory.
  Each substitution passes a scaled backward residual against its original
  matrix. Corrupted factors, singular solves and exhausted Newton iterations
  trigger bounded step retries. Breakpoints clear factors and the frozen J.
- Limits: 12 Newton iterations, 32 retries, 256 rows per coupled stage matrix,
  one million retained dense coefficients, plus public step/RHS budgets.
  Diagonal systems use independent stage blocks; symbolic diagonal Jacobians
  avoid preparing an n-by-n derivative array. General sparse/block solvers,
  GPU MP LU and matrix-free Newton are not implemented.
- Dense queries, first derivatives, reverse integration, interior initial data,
  one-sided breakpoints, terminal events and restarts use the existing API.
  Time-polynomial isolation remains available. State-polynomial events
  explicitly report sign-detection fallback; strict polynomial mode rejects.
- Numerical work/storage/retry limits return `complete=False` on the actual
  accepted domain. Queries beyond that domain fail. Unsupported input raises.
  `implicit_diagnostics` reports stages, precision, attempts/rejections,
  Newton/linear work, refreshes, retained coefficients and residual maxima.
  Interior joins retain separate left/right diagnostics.

## Validation and reproducibility

The focused Radau tests cover 30/50/80 digits, independent exponential and
Riccati oracles, coupled state transformations, callback Jacobians, central
differences, forward/reverse events and breakpoints, partial-domain budgets,
real Newton retries, tableau moments through 41 stages, stage-dependent block
assembly, factor keys and deliberate LU corruption. The broader ODE suite
also covers equation lowering, events and unchanged backends.

`tests/benchmarks/physics_d2.py` retains complete reusable solutions and times
192 public NumericArray queries separately. Setup, solve and query times are
reported; oracle and off-mesh differential-defect checks are outside timing.
A sequential parent watchdog polls child RSS and enforces 60 seconds / 512 MiB
per ordinary case. It is a polling watchdog, not an allocation guarantee.
Source/native hashes and Python/platform information accompany each receipt.
The existing D1 native extension was reused; no C++ change or rebuild is needed.

The authored controls include slow manifolds, genuine stiff nonlinear
transients, LogGamma callbacks, a coupled transformation and the reviewed RG
source. Requested sample-error targets are 1e-20, 1e-35 and 1e-60 for 30, 50
and 80 working digits, with tolerances two decimal orders tighter. Requested
precision alone never determines whether a benchmark passes.

The Mathematica driver uses the same equations, initial data, domains and 192
query times. It requests matching guarded arithmetic and tolerance goals,
`InterpolationOrder->All`, and the documented stiff extrapolation method.
RG controls use Automatic. Full-domain completion is checked before queries;
timeouts and partial results are recorded, never extrapolated or called wins.
Wolfbook reuses the existing shared kernel `k-a84e968e`; no additional kernel
is launched. Each case has 60-second and 512-MiB additional-memory constraints.
Timings are observational on a shared Apple M5 Max host, not isolated lab results.

## Source reductions and remaining scope

RG controls reuse the reviewed Stage 7 transcription attributed to Eichhorn,
Gyftopoulos and Held. The two-state reduction freezes eighteen spectators.
The twenty-state control uses the previously documented UV gauge reduction
and a short backward interval [−0.1,0], with normalized initial states one.
The original already-true Boolean event is explicitly disabled. These are
source-derived controls, not full notebook replay, a full Higgs workflow or
reproduction of a paper's prediction.

Default high stage counts can exceed the coupled 256-row limit: a twenty-state
system at 30 digits must explicitly choose a smaller stage count (the receipt
uses seven). Storage limits count coefficients rather than total resident bytes.
Residual/sampled dense checks are not global error bounds; `certified=False`
and `accuracy_digits=None` remain. mpmath private LU APIs are a compatibility
risk guarded by tests, and large pure-Python MP factorizations remain expensive.
No automatic stiff switching is enabled. D3 smooth sensitivities can proceed;
large coupled MP acceleration, broader RG/Higgs validation and automatic dispatch
require further work.

## Attribution

Credit John C. Butcher for collocation/order theory; Fredrik Johansson and mpmath
contributors for MP arithmetic, Gauss–Jacobi quadrature and pivoted LU; Astrid
Eichhorn, Zois Gyftopoulos and Aaron Held for the source RG equations; and
Wolfram Research for independent numerical reference results and the
[documented extrapolation method](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html).
See [central credits](numerical-methods-credits.md#d2-opt-in-multiprecision-radau-27-october-2026)
and [D1 references](physics-r3b-method-study.md). This is original adapter code
implementing established mathematics. No external implementation was copied,
no new dependency added, and no novel method or GPU acceleration is claimed.

## Measured results

All 20 ordinary Python cases completed under the 60-second/512-MiB watchdog;
all 18 analytic cases met their independent sample-error targets. Maximum
reported process peak RSS was **146.1 MiB** (including the loaded native module).
These are retained-solution measurements, not D1's streamed-step timings.

| Control | Digits | Initial D2 solve + 192 queries | Optimized D2 | Mathematica comparison |
|---|---:|---:|---:|---:|
| Slow manifold, K=100 | 30 | 0.589 s | 0.590 s | 0.419 s |
| Slow manifold, K=100 | 50 | 2.513 s | 2.479 s | 4.657 s |
| Slow manifold, K=100000 | 80 | 13.397 s | 11.994 s | time/memory limit |
| Nonlinear transient, K=100 | 30 | 1.491 s | 1.499 s | 0.100 s |
| Nonlinear transient, K=100 | 50 | 7.514 s | 7.095 s | 0.927 s |
| Nonlinear transient, K=100 | 80 | 60-second timeout | 38.984 s | 35.309 s |
| Nonlinear transient, K=100000 | 80 | 54.685 s | 35.969 s | 33.926 s |
| LogGamma callback, K=100 | 30 | 0.527 s | 0.474 s | 1.705 s |
| Coupled transformation, K=100 | 30 | 1.507 s | 1.269 s | 0.527 s |
| Two-state frozen RG | 30 | 0.239 s | 0.221 s | 0.0038 s |
| Twenty-state UV RG | 30 | 25.602 s | 16.942 s | 0.0291 s |

All completed analytic Mathematica cases also met the corresponding sample-error
targets. Four slow-manifold cases hit the explicit combined time/memory limit;
these are not successful results or numerical speed ratios. The selected
extrapolation comparison is not a claim to the fastest possible Mathematica
configuration. There is **no blanket performance win**: low/moderate-precision
transients and especially the coupled RG system remain substantially slower.
Single-run shared-host timings do not establish small percentage improvements.

The RG optimization reduced factorization count from nine to six and Jacobian
calls from six to one, while retaining six dense intervals and 27 Newton
iterations. This explains a concrete reduction in work; it does not eliminate
the cost of the 140-by-140 MP coupled stage factorization. The high-precision
nonlinear fallback eliminates the observed 60-second failure. A trial policy
that held step sizes to reuse factors increased the number of high-precision
steps and was rejected; accepted-step control retains continuous step growth.

Independent RG validation samples three interior/endpoint times against separate
55- and 75-digit Mathematica references. Two-state/20-state scaled differences
are **2.39e-30 / 2.46e-30**, reference refinements **1.14e-45 / 5.81e-43**, and
sampled original-equation differential defects **2.93e-41 / 1.07e-34**. These
are independent numerical checks on the stated reductions, not certificates.

Receipts and rerun sources:

- [Initial D2 Python receipt](../../tests/benchmarks/physics_d2_python_initial.json),
  [optimized receipt](../../tests/benchmarks/physics_d2_python.json),
  [Python driver](../../tests/benchmarks/physics_d2.py).
- [Mathematica receipt](../../tests/benchmarks/physics_d2_mathematica.json),
  [authored source](../../tests/benchmarks/physics_d2_mathematica.wl),
  [Wolfbook entry](../../tests/benchmarks/physics_d2.wb).
- [Python RG validation](../../tests/benchmarks/physics_d2_rg_validation_python.json),
  [Mathematica refinement](../../tests/benchmarks/physics_d2_rg_validation_mathematica.json)
  and the corresponding `physics_d2_rg_validation.py/.wl` drivers.

The ordinary optimized receipt records the original driver hash at `0ebf812`;
subsequent driver-only changes add signal cleanup, the bounded scale sweep and
RG validation routing. All three production ODE module hashes still match that
receipt. The initial receipt records the pre-commit base plus exact source hashes.

## Larger-state sweep and checks

The [bounded scale receipt](../../tests/benchmarks/physics_d2_scale.json) uses
K=10^8, n=2/20/100 and 30/50/80 digits, retaining all dense output and 192 public
queries. `--scale-quick` applies a **20-second** watchdog per case; the ordinary
suite retains its 60-second limit. Six of nine scale cases completed and met the
analytic sample targets; the other three hit the time limit, not the RSS limit.

| States | 30 digits | 50 digits | 80 digits |
|---:|---:|---:|---:|
| 2 | 0.548 s | 2.256 s | 11.486 s |
| 20 | 2.527 s | 8.435 s | >20 s limit |
| 100 | 11.772 s | >20 s limit | >20 s limit |

The completed 100-state case achieved sampled error 6.94e-30 against a 1e-20
target. This is a diagonal-system scale result, not evidence for unrestricted
large coupled MP matrices. The coupled 256-row guard and dense-storage budget
are tested explicitly. No subprocess remains running after the benchmark suite.

Final targeted validation: **103 ODE tests plus nine help tests passed** (112 total); the known unrelated missing-export help test was deselected after recording its failure. The five updated public ODE reference pages and their executable examples pass.
A broader help/reference attempt exposed pre-existing unrelated failures:
`stieltjes_gamma` has no help record at base 217700f, and the frozen D1 native
extension rejects the existing LaTeX `page_width` example. The catalogue also
reports the existing missing `integrate_numeric` related page. These are recorded
rather than folded into this numerical implementation or concealed by a global
"all tests pass" claim.

## Follow-up priorities

1. Measure a transformed frozen-Jacobian stage solve before expanding the
   coupled-size guard. The current n*s matrix is the largest practical gap;
   diagonal/Schur stage transformations or a native MP factor backend need
   independent residual/conditioning tests, including fallback to full Newton.
2. Tune stage/order selection against achieved dense accuracy and full output
   cost; fixed stage count based on requested digits can overspend at looser
   tolerances. Preserve documented overrides and rerun the same accuracy gates.
3. Add general sparse/block structure and larger coupled controls before any
   automatic stiff dispatch. GPU machine arithmetic alone cannot satisfy this
   MP precision contract. No GPU speed claim is made.
4. Proceed independently with D3 smooth forward sensitivities; full event-reset,
   grazing and adjoint contracts remain separate.
