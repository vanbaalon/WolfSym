# D3: smooth sensitivities, shooting Jacobians and inverse branches

27 October 2026. D3 delivers the first **smooth real** derivative-of-solution
contract. Implementation baseline: `eafafa4`; optimization, documentation and
validation follow in a separate commit. These are Python interfaces; no general
ParametricNDSolve conversion or differentiable adaptive-control-flow claim is made.

```python
from wolfsymb import symbols, ODESystem, solve_sensitivities, inverse_branch

t, y, a = symbols('t y a')
s = solve_sensitivities(ODESystem([a*y], [y], t, parameters={a: 2}),
                        (0, 1), [1], parameters=[a], initial_state=True,
                        digits=30)
assert s.complete
state = s(1)                  # original state shape
S = s.sensitivities(1)         # n by (parameters + selected initial states)

x = symbols('x')[0]
branch = inverse_branch(x+x**3, (0, 2), monotonic='increasing', digits=30)
assert float(branch(2)) == 1
assert float(branch.derivative(2)) == .25
```

## Forward variational equations

The implementation integrates `S' = f_y S + f_p`, with explicit parameter seeds
`dy0/dp` (zero by default) and optional identity initial-state seeds. The original
symbolic RHS is retained before parameter substitution, so differentiating a
bound constant does not silently erase parameter dependence. Selected parameters
must be distinct bound symbols. Callback parameter columns instead have explicit
labels and a supplied `parameter_jacobian(t,y,ctx=)`; state Jacobians must also be
supplied unless symbolic differentiation is available.

`SensitivitySolution` preserves primal calls, first derivatives, components and
numeric-function adaptation. `sensitivities(t, order=0, digits=None)` returns an
(n,m) NumericArray; order one differentiates its dense representation. Column
labels are in `sensitivity_columns`. The `augmented` ODESolution exposes the full
integration; work counters and segments describe that augmented system. Actual
partial domains, public work budgets and precision limits apply to both views.
Automatic sensitivity restart raises because silently replacing derivative seeds
would change their meaning.

All augmented entries participate in local error control. Exact symbolic
augmentation preserves the existing Taylor DAG and exact polynomial-closure
routes; explicit MP Radau is available within its coupled-size limit. Machine
callback products use NumPy, the machine ODE adapter avoids per-element arbitrary
precision wrappers, and ordinary real derivative arrays use a validated fast
conversion. MP products skip represented zero entries. These are implementation
optimizations, not new integration methods.

The preparation limit is 64 columns and 1024 augmented states, in addition to
backend limits. MP finite-precision input/parameter data cannot be promoted.
Complex states/constants and nonsmooth/nonanalytic symbolic heads are rejected.
Events, breakpoints, resets and event-time sensitivities are explicitly outside
this first contract; callback smoothness and domain validity are the caller's
responsibility. No adjoints, higher variational orders or global derivative error
certificate is supplied. Requested digits are not certified accuracy digits.

## Sensitivity-based shooting

Existing finite-difference shooting remains the default. Opt in by supplying all
three callbacks:

- `sensitivity_rhs(t,y,parameters,ctx=)` returns df/dparameters (n by p).
- `initial_jacobian(parameters,ctx=)` returns dy0/dparameters (n by p).
- `boundary_jacobian(start,end,parameters,ctx=)` returns the three matrices
  dB/dstart, dB/dend and dB/dparameters (p by n, p by n, p by p).

Single and multiple shooting assemble boundary/continuity Jacobians by the chain
rule. Internal shooting states have zero parameter seed and identity local-state
seed, with the negative identity included in continuity constraints. A bounded
one-point cache shares a residual evaluation and its Jacobian only at identical
unknowns and arithmetic precision. It never caches across separate shooting calls.
`flow_integrations` and `jacobian_method` expose the difference in work. The
existing amplification gate uses the computed initial-state tangent in this mode,
instead of extra perturbed flows; it is still a numerical diagnostic.

The authored normalized Dirichlet-mode control solves y''=-lambda*y with
zero endpoint values and integral(y²)=1. The recovered first branch has
lambda=pi² and initial slope=pi*sqrt(2). This supplies a physics-oriented boundary
and normalization test of the chain rule, rather than only decoupled exponentials.
Multiple-shooting tests independently cover initial-data and boundary parameter
dependence. MP shooting is tested at 30 working digits with an explicit local
accuracy target; the arbitrary-precision callback Taylor fallback can be costly,
so those controls select Radau explicitly. This is not a claim that every shooting
problem becomes fast or well-conditioned.

## Prepared scalar inverse branches

`inverse_branch` solves f(x)=z on fixed real bounds and computes dx/dz=1/f'(x).
The caller must declare a **known** increasing or decreasing smooth restriction.
Thirty-three derivative samples, endpoint-range checks and checks at evaluated
root points reject detected folds, near-zero slopes and contradictions. They
cannot prove global monotonicity, detect every hidden turning point or certify
uniqueness. This limitation is part of the API, not an inferred completeness claim.

At most four roots are cached. Value and derivative queries at an identical target
share the solve; root budgets are explicit and failed roots raise. The source
function/data must remain unchanged after preparation. The image interval is the
query domain; extrapolation and precision promotion fail. `as_numeric_function()`
allows composition with existing root/quadrature workflows and supplies the
implicit derivative. Tests integrate the inverse of x+x³ to recover 5/4 and reject
ambiguous/singular branches. Derivatives of arbitrary multivalued inverse
relations, continuation across folds and source-error certification remain open.

## Validation and resource discipline

Final targeted run: **138 tests passed**, covering 26 new D3 tests, 103 existing
ODE regressions and nine help checks. The previously recorded unrelated missing
`stieltjes_gamma` help-record test was deselected. Seven updated/new reference
pages and their executable examples pass; no whole-project release claim is made.

Analytic controls cover exponential parameter/initial-state derivatives at
15/30/50 digits and 1/4/20 parameters, with independently perturbed 70-digit
solutions; nonlinear Riccati flow with nonzero initial derivative seeds; a coupled
oscillator and reverse integration; dense derivative queries, partial domains,
callback shapes/precision, unsupported events/nonsmooth/complex inputs, bounded
inverse caches and failures. Single/multiple shooting are compared with existing
finite differences and analytic solutions, including unstable-flow rejection and
the normalized mode.

[Python controls](../../tests/benchmarks/physics_d3.py) run sequential child
processes, with 45-second / 512-MiB RSS polling limits. Ordinary flow measurements
include preparation, solving and 192 dense sensitivity queries. A separate warm
receipt contains three measured repetitions after one warm-up per child. MP
finite differences use 50 digits and h=1e-12 to meet the same 1e-20 derivative-error
target as the 30-digit variational flow; machine differences use h=1e-4 and a
1e-7 target. Working precisions differ deliberately to compare achieved errors,
not an arbitrary identical precision label. Validation is outside timing.

Mathematica 15.0.1 uses the same authored augmented equations, parameters, domain
and 192 output times, with independent analytic errors. It uses Automatic with
InterpolationOrder->All, machine/50-digit arithmetic and matching local-control
orders. Python cold measurements include first SciPy import; Mathematica runs in
the already-loaded shared kernel. Warm Python medians therefore supply the more
useful comparison, but they remain shared-host observations rather than isolated
performance guarantees. No new Wolfram kernel, downloaded notebook execution,
GPU dependency or unbounded background benchmark was introduced.

## Attribution and remaining work

Credit the SUNDIALS/CVODES contributors for the maintained
[forward sensitivity formulation and error-control guidance](https://sundials.readthedocs.io/en/latest/cvodes/Usage/FSA.html),
and Francesco Biscani, Dario Izzo and heyoka contributors for
[variational ODE examples and interfaces](https://bluescarni.github.io/heyoka.py/notebooks/var_ode_sys.html).
The equations, shooting chain rule and implicit function theorem are established
mathematics. This is original adapter code, not a source port or a novel method.
NumPy and the existing SciPy/mpmath/WolfSymb numerical engines retain their
existing credits. Wolfram Research supplies independent numerical references.
See [central credits](numerical-methods-credits.md#d3-smooth-sensitivities-and-inverse-branches-27-october-2026).

D3's smooth subset is delivered; event-time/reset/grazing sensitivities and adjoints
remain separate work. D4 starts with machine BVP collocation and normalized
boundary-layer/mode controls, then continuation through a fold. The D2 coupled
MP factorization gap remains open, and MP variational preparation/evaluation
remains an optimization target. The dense-output follow-up below identifies and
reduces one measured bottleneck; it does not enable automatic stiff dispatch.

## Measurements

Every case in the 20-case cold suite and the 20-case warm suite completed and
met its independent error target. The warm suite uses three measured repetitions
after one warm-up per case. Peak process RSS across them was **129.2 MiB**.
No watchdog limit was hit. Timings below are seconds, including preparation and
full outputs; Python entries are warm medians, Mathematica entries are single
runs in the existing kernel.

| Parameters | Requested derivative accuracy | Forward sensitivities | Refined finite differences | Mathematica variational equations |
|---:|---:|---:|---:|---:|
| 1 | 1e-7 | 0.0030 | 0.0062 | 0.0047 |
| 4 | 1e-7 | 0.0048 | 0.0239 | 0.0033 |
| 20 | 1e-7 | 0.0157 | 0.1224 | 0.0093 |
| 1 | 1e-20 | 0.0204 | 0.0358 | 0.0150 |
| 4 | 1e-20 | 0.0480 | 0.1478 | 0.0151 |
| 20 | 1e-20 | 0.2017 | 0.7134 | 0.0259 |

The 20-parameter machine flow is about **7.8 times faster than finite differences**
in this control, with one integration instead of forty. The MP control is about
3.5 times faster than refined differences. Mathematica remains faster on most
rows, particularly the MP cases; a single small machine timing is not evidence
of general superiority. Both sides passed their stated analytic target checks.

| Shooting control | Sensitivity / difference integrations | Warm sensitivity time | Warm difference time |
|---|---:|---:|---:|
| One independent parameter | 4 / 19 | 0.0042 | 0.0080 |
| Four independent parameters | 4 / 58 | 0.0082 | 0.0295 |
| Twenty independent parameters | 4 / 266 | 0.0604 | 0.2895 |
| Normalized Dirichlet mode | 5 / 42 | 0.0248 | 0.0673 |

Initial D3 cold twenty-parameter sensitivity shooting took 0.607 seconds, versus
0.473 for finite differences. After batching tangent products, using the machine
ODE callback adapter and validating raw derivative matrices before conversion,
the final cold times are **0.252 / 0.499 seconds**. The repeated warm comparison
above confirms a practical benefit. The much smaller integration count does not
translate into the same speed factor because augmented-state work is larger.

Receipts:

- [Initial Python baseline](../../tests/benchmarks/physics_d3_python_initial.json),
  [final cold suite](../../tests/benchmarks/physics_d3_python.json),
  [three-repeat warm suite](../../tests/benchmarks/physics_d3_warm.json).
- [Mathematica results](../../tests/benchmarks/physics_d3_mathematica.json),
  [authored WL driver](../../tests/benchmarks/physics_d3_mathematica.wl),
  [Wolfbook entry](../../tests/benchmarks/physics_d3.wb).
- [Normalized-mode fixture](../../tests/benchmarks/physics_d3_mode.py) and
  [regression tests](../../tests/unit/test_numerics_sensitivities.py).

The baseline receipt predates its source commit and includes exact source hashes.
Final Python receipts include production-source/native hashes and environment
information. The frozen D1 native extension is reused; no native rebuild or GPU
code is needed. Broad pre-existing help/LaTeX catalogue failures recorded in D2
remain outside this stage; targeted ODE/reference examples are checked separately.

An inverse-quadrature regression exposed machine bracket termination before the
residual passed on a moderately sloped branch. The inverse adapter now requests
step tolerances two orders tighter than its target-scaled residual control.
A separate callback test exposed lost float32 provenance through generic
Jacobian flattening; the sensitivity adapter validates the raw callback entries
before conversion. Both are covered by regressions and the final receipts.


## Dense Taylor optimization follow-up — 27 October 2026

Profiling the 20-parameter, 30-digit control identified repeated dense polynomial
queries as the main cost: about 71% of profiled end-to-end time was in
`sensitivities`, mostly mpmath polynomial evaluation. Symbolic augmentation was
not the dominant cost. The comparison below supersedes the earlier performance
table for this follow-up; the earlier receipts remain historical evidence.

Repeated MP Taylor queries now prepare the existing FLINT nfloat interpolant
with polynomial degrees up to 256. Preparation starts on the eighth query of each
derivative order, and at most two tables are retained per solution segment.
Real and imaginary coefficient channels are packed separately. Original
coefficients remain available to defect checks and polynomial event isolation.
The existing public domain, precision and partial-solution checks still apply.
Decimal transfer uses five guard digits beyond the integration context; native
arithmetic has its existing additional guard precision. This is approximate point
arithmetic, not an enclosure or a new accuracy certificate.

Older extensions, absent nfloat support, degrees above 256 and contexts above
1195 digits retain mpmath evaluation. Unsupported native arithmetic also falls
back, with the failed route disabled for that segment/order. No trajectory or
cross-solve cache is introduced. Taylor DAG preparation additionally specializes
multiplication by a known constant series, avoiding convolutions with its known
zero higher coefficients. This benefits ordinary ODEs as well as sensitivities.

Both Python variants used the **same freshly built native binary**, with SHA-256
`ffa03e02912a6fde3c9602a5c3ca0e629ef48e3f9e13755cc993f84e91898e40`.
The baseline uses Python sources from `361c68b`; the additive native degree
extension is unused by its old Python path. Source hashes in receipts describe
the respective checkout files, not an assertion that the old binding source
produced that common binary. Builds and comparisons ran outside Dropbox, with
two compiler workers and sequential benchmark subprocesses. Each Python case
has a 45-second/512-MiB watchdog, one warm-up and three measured repetitions.
The complete 20-case suites passed every analytic target; peak Python RSS was
131.2 MiB. Mathematica was rerun through Wolfbook in the existing idle kernel,
with one warm-up and three measured repetitions and the same per-case bounds.
No new kernel or GPU dependency was introduced.

| Parameters | Derivative target | Parent Python (s) | Optimized Python (s) | Speedup | Warm Mathematica (s) |
|---:|---:|---:|---:|---:|---:|
| 1 | 1e-20 | 0.02044 | 0.00976 | 2.09x | 0.00665 |
| 4 | 1e-20 | 0.04836 | 0.01906 | 2.54x | 0.01059 |
| 20 | 1e-20 | 0.20201 | 0.07428 | 2.72x | 0.02331 |

These timings still include preparation, integration and all 192 full dense
sensitivity outputs. Tolerances and achieved-accuracy targets did not change.
The 20-parameter Python derivative error remains approximately 4.3e-30. Ordinary
20-parameter refined finite differences also improve from 0.731 to 0.320 seconds
(2.29x), because their primal Taylor solutions use the same dense evaluator.
Machine paths were not optimized by this patch and their small timing variation
is not a claimed gain. Mathematica remains about 3.2x faster on the largest MP
case; the new warm Mathematica timings should not be compared with its earlier
single-run measurements as evidence of a Python regression.

A separate degree-40 crossover sweep includes fresh preparation and 1/4/8/16/32/
192 queries for widths 1 and 21. At 192 queries the widths improve about 3.0x and
6.5x respectively. Native preparation makes the eight-query cases slower;
break-even in this sweep is 32 queries for width one and 16 for width 21.
The eight-query trigger avoids preparing tables for one-shot defect evaluations;
it is an amortization heuristic, not a universal optimal query count.

Validation: 178 distinct targeted tests passed across ODEs, sensitivities, events,
Radau, dense polynomials and existing interpolation/observable workflows. The ten
new dense-output tests cover 30/80/200 digits, complex coefficients, mixed/zero
rows, both derivative orders, backward integration, domain/precision rejection,
native degree bounds, old-extension fallback and native failure fallback.
No global release or speed superiority claim follows from these focused checks.

Receipts and reproducible drivers:

- [Parent warm suite](../../tests/benchmarks/physics_d3_dense_parent.json),
  [optimized warm suite](../../tests/benchmarks/physics_d3_dense_optimized.json).
- [Parent crossover](../../tests/benchmarks/physics_d3_dense_crossover_parent.json),
  [optimized crossover](../../tests/benchmarks/physics_d3_dense_crossover_optimized.json).
- [Warm Mathematica receipt](../../tests/benchmarks/physics_d3_dense_mathematica.json),
  [WL driver](../../tests/benchmarks/physics_d3_dense_mathematica.wl).
- [Python driver](../../tests/benchmarks/physics_d3.py): `--warm --output FILE`
  runs the full suite; `--dense --output FILE` runs the crossover sweep.

Credit Fredrik Johansson and the FLINT contributors for nfloat arithmetic, and
Johansson and the mpmath contributors for the retained fallback. Horner evaluation
and constant-series specialization are established techniques, implemented here
through the existing library adapter; no third-party source was copied.
[FLINT's primary nfloat documentation](https://github.com/flintlib/flint/blob/main/doc/source/nfloat.rst)
describes its packed representation and rounding limitations. Existing dependency
licenses/notices continue to apply. The native extension must be rebuilt to use
the fast dense path; older installed binaries continue to work via the fallback.
Remaining costs include Taylor convolutions and numeric output conversion, as
well as the separately documented D2 coupled implicit-factorization gap.


## N5a dense-output follow-up (28 October 2026)

[N5a](physics-n5a-dyadic-dense.md) replaces internal decimal transport with exact
dyadic transfer on supported rebuilt native extensions and raises the bounded
native degree limit from 256 to 512. This also serves repeated sensitivity and
Radau dense queries. Original coefficients remain available to defects and event
isolation; returned values remain approximate. The D3 tables above are historical
measurements, not rerun results. The new benchmark uses physical coupled states
and full output; it does not claim a new sensitivity-specific speed factor.
