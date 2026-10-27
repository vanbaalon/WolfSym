# R2: numerical observables, fitting and declared interpolation

27 October 2026. Implemented on the R1 baseline `ff00e8b`, without modifying the
shared native binary or the downloaded notebooks. R3 (general MP stiffness and
stronger event detection) is next in the [round-two plan](physics-numerics-round2-plan.md).

## Delivered behavior

- `find_minimum`, `classify_extremum` and new `find_maximum` accept scalar
  `NumericFunction`, ordinary machine callbacks, interpolants and ODE observables.
  Function domains intersect explicit bounds. Symbolic/supplied gradients are
  used when available; otherwise bounded centered/one-sided second-order stencils
  at two step sizes estimate them. Callback Hessians difference gradients,
  symmetrize the full matrix and report discrepancy/skew estimates. Full tangent
  spectra remain in the classification. `estimated_local_minimum/maximum` and
  `unresolved_derivatives` cannot be mistaken for symbolic curvature evidence.
  Supplied derivatives are trusted, not independently certified.
- `find_maximum` preserves the original objective's value, curvature and multiplier
  signs. With the existing convention `gradient(f)-A.T*lambda=0`, active inequality
  multipliers for maxima are negative. Symbolic constraints remain machine-only;
  MP extrema support unconstrained/box problems. No global certificate is claimed.
- `find_fit` recognizes models exactly linear in their parameters and uses SVD,
  including underdetermined/rank-deficient minimum-norm solutions. Machine fitting
  calls SciPy GELSD; 16–200-digit fitting calls mpmath SVD with guard precision.
  Positive weights, residuals, rank, singular values and conditioning are exposed.
  A rank-deficient residual solve can converge without identifiable coefficients.
- Nonlinear/bounded fits and the explicit `least_squares` API use SciPy's machine
  trust-region reflective solver. Exact/supplied Jacobians are preferred; otherwise
  bounded three-point differences are labeled estimated. Convergence requires a
  projected-gradient check as well as backend success. `max_evaluations` counts
  SciPy base evaluations; the returned count also includes finite-difference
  probes and final residual validation. General nonlinear MP fitting is rejected.
- Python interpolation keeps its linear default (Hermite when slopes are supplied).
  Declared `cubic` uses local polynomial slope estimates in C1 Hermite pieces;
  `pchip` supplies real shape-preserving C1 pieces. `local-cubic` selects four
  nearest knots to each interval midpoint, preferring centered windows on distance
  ties, and uses local Lagrange polynomials. Its derivative can jump at knots;
  the left piece is selected there. This bounded convention was checked against
  Mathematica at machine/50 digits and on 20 additional seeded nonuniform grids.
  It is not a claim of complete equivalence across all Wolfram interpolation modes.
- Converted/native WS `Interpolation` now defaults to `local-cubic`; explicit
  order 1 stays linear and supplied derivatives select Hermite. Python's default
  is unchanged. `integrate` integrates stored pieces analytically, including
  reversed bounds and complex/vector values. PCHIP rejects complex data.
- Reports retain source/interpolation error metadata. Polynomial integration has
  zero quadrature-discretization error, but roundoff and original-function errors
  remain unproved. No confidence intervals, statistical noise model, rigorous
  coefficient bounds or automatic accuracy promotion are invented.

Reference pages: [find_fit](../reference/find_fit.md),
[least_squares](../reference/least_squares.md),
[find_maximum](../reference/find_maximum.md),
[interpolation](../reference/interpolation.md). The converter has a deliberately
small option/starting-form subset; partial approximate substitutions into an
otherwise symbolic expression retain the existing bridge limitation.

## Source-derived composition and checks

The authored [Python fixture](../../tests/benchmarks/physics_round2_r2.py) extends
R1's short cosmology equations/parameters from David Andriot's *Phantom matters*,
[arXiv:2505.10410v2](https://arxiv.org/abs/2505.10410v2), ancillary `Solutions.nb`.
It solves on e-fold time [-1/4,1/4], forms the scalar EOS `(K-V)/(K+V)`, samples
16 equally spaced times, fits against scale factor `exp(time)` with
`w0+wa*(1-a)`, and searches for the bounded EOS maximum. This is a reduced
mathematical workflow, not the notebook's full evolution or original fit grid.

At 50 digits the fit gives approximately
`w0=-0.76972231978689895021234233734635170219793371588074`,
`wa=-0.41625331708905438646049893977016715019010187560508`.
Its residual norm is about **0.02161715215455**: model mismatch persists under
precision refinement and must not be interpreted as random observational noise.
The bounded maximum is about **-0.66207710277857675124**, at time **1/4**.

[Python workflow data](../../tests/benchmarks/physics_round2_r2_workflow.json) and
[Wolfram reference data](../../tests/benchmarks/physics_round2_r2_workflow_mathematica.json)
retain the numbers. The reference uses ten guard digits for MP ODE integration,
then fits at the declared precision. Maximum coefficient differences are about
2.1e-11, 8.4e-31 and 1.1e-50 at 15/30/50 digits. Python's 30→50-digit coefficient
change is below 1e-27. This refines the source solve before tightening optimizer
tolerances; neither implementation's requested precision certifies the ODE error.

Wolfram's boundary search emits `InterpolatingFunction::dmval`,
`FindMinimum::reged` and/or `FindMaximum::lstol` messages. They are retained in the
[authored Wolfbook notebook](../../tests/benchmarks/physics_round2_r2.wb), not counted
as clean optimizer convergence. Independent endpoint values and positive one-sided
objective derivatives are exported and checked; value agreement is about 2.3e-12,
4.1e-32 and 5.9e-51. The initial general-constraint Wolfram probe also stepped
roughly 1e-8 outside the domain; final comparison uses the bounded variable form.

The unit suite additionally covers 15/50-digit complex cubic reproduction,
nonuniform knots, PCHIP monotonicity/SciPy agreement, vector integration, precision
rejection, rank deficiency, underdetermined/weighted fits, nonlinear box fitting,
evaluation-budget failure, numerical derivative provenance, signed maximum
multipliers, ODE-expression adaptation and converted source-pole exclusions.
Nonuniform stencil tests caught and corrected the initial fixed-centered stencil;
this is why the default-conversion claim is restricted to the validated subset.

## Scaling and optimization

The table below is generated from raw five-repeat runs in sequential **A–B–B–A**
order: A re-evaluates the linear model for final residuals; B reuses the already
computed exact linear design. This changes neither factorization nor diagnostics.
A is a reproducible switch in the benchmark, not a comparison against nonexistent
R1 fitting APIs. Each row pools ten Python timings; the Wolfram median uses five.
First calls/import/preparation are retained in raw samples; medians mostly reflect
warm libraries. Input data construction and analytic error checks are outside the
timed section; result construction remains inside it.

| Case | Digits | Samples | WolfSymb ms | Mathematica ms | A baseline ms |
|---|---:|---:|---:|---:|---:|
| Fit | 15 | 16 | 0.235 | 0.021 | 0.258 |
| Interpolation + values + integral | 15 | 16 | 0.334 | 0.053 | 0.344 |
| Fit | 15 | 256 | 2.084 | 0.058 | 2.483 |
| Interpolation + values + integral | 15 | 256 | 3.003 | 0.798 | 2.896 |
| Fit | 15 | 4096 | 33.748 | 0.304 | 38.269 |
| Interpolation + values + integral | 15 | 4096 | 47.120 | 10.862 | 44.724 |
| Fit | 50 | 16 | 1.282 | 0.482 | 1.345 |
| Interpolation + values + integral | 50 | 16 | 1.102 | 0.350 | 1.085 |
| Fit | 50 | 256 | 12.893 | 0.675 | 12.682 |
| Interpolation + values + integral | 50 | 256 | 16.755 | 2.135 | 16.109 |
| Fit | 50 | 4096 | 195.679 | 13.355 | 203.851 |
| Interpolation + values + integral | 50 | 4096 | 270.841 | 32.781 | 285.097 |

These are observed API costs, **not an equal-output algorithm race**. WolfSymb
returns per-sample NumericValue residuals, SVD/rank/conditioning and metadata;
Wolfram `FindFit` returns parameter rules. Interpolation includes construction,
all midpoint evaluations and polynomial integration in both systems. At 50 digits
Python starts from exact rationals and retains guard precision, while Wolfram
starts from 50-digit data. These differences are explicit; they do not erase the
substantial remaining performance gap. No claim of beating Mathematica is made.

The machine profile identified repeated model dispatch as avoidable. Design reuse
helps the larger fits; MP SVD, data conversion and output packing remain costs.
Small timings and control variations should not be overinterpreted. Future work:
batch design evaluation, reduce Python validation/packing overhead, and benchmark
native thin QR/SVD at MP before adding a dependency. Keep full residuals/rank
checks in comparisons. GPU acceleration is neither used nor claimed useful here.

Reproduction: run `tests/benchmarks/physics_round2_r2.py --output FILE --repeats 5`,
with `--repeat-model-evaluation` for A and `--workflow` for the source composition.
Run the authored `.wb` on an existing Wolfbook kernel only. Four processes were
run sequentially with a 60-second external timeout each. Largest fixture: 4096
samples and two fit parameters, well below the 250000-design-entry API limit.
Peak RSS/version/source/native hashes are in each raw JSON; a 512 MiB RSS review
budget was used. RSS includes imports and allocator high-water marks, not just
matrix storage. No BLAS thread environment override was set. The shared desktop
is not a dedicated benchmark host.

Raw files: [A1](../../tests/benchmarks/physics_round2_r2_baseline_a.json),
[B1](../../tests/benchmarks/physics_round2_r2_optimized_a.json),
[B2](../../tests/benchmarks/physics_round2_r2_optimized_b.json),
[A2](../../tests/benchmarks/physics_round2_r2_baseline_b.json),
[Mathematica](../../tests/benchmarks/physics_round2_r2_mathematica.json).
Scalar cubic controls have interpolation errors below 1e-14 at machine precision
and 1e-48 at 50 digits. Exact linear-fit coefficients round to the analytic values;
that special control does not establish general fitted-coefficient accuracy.

## Attribution and remaining scope

[Credits](numerical-methods-credits.md) identify Fritsch–Butland/Moler PCHIP,
Branch–Coleman–Li/SciPy TRF, LAPACK GELSD, mpmath SVD and the source fixture.
This unit uses existing optional dependencies and original adapters/formula
implementations; no new external source code is copied. The newer implicit,
continuation, quadrature and sparse algorithms in the
[literature ledger](physics-numerics-round2-literature.md) remain scheduled work.

## Release validation

The isolated R2 tree passed **249 targeted Python tests**, covering numerical
workflows, roots, acceleration, ODE formulations, quadrature, constraints,
conversion and editor metadata; **11 reference pages** had no failing examples;
all **8 editor JavaScript tests** passed. The reference checker also reported the
pre-existing global `integrate_numeric` missing-related-page warning, outside these
entries. Final source/native identities and full timing samples are retained in
the benchmark JSON. Peak RSS in the four Python benchmark processes was about
123 MiB. The final recorded 4096-sample fit improvement from residual reuse was
about **12% at machine precision** and **4% at 50 digits**, with visible run-to-run
variation; it does not close the Mathematica gap.

## Subsequent performance follow-up

[Prepared designs and local polynomials](physics-r2-performance.md) measures the
next implementation on frozen parent/new code, including 16384 samples. It replaces
the batching proposals above with delivered code; the original measurements stay
here as historical evidence. Mathematica still leads the refreshed API timings.
