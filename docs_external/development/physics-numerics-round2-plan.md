# Next numerical round: notebook workflows, missing capabilities and performance

27 October 2026. Planning baseline: **`30dc40e`**. Status: **R1–R2 implemented and validated; R3a polynomial events implemented; R3b and R4–R10 remain planned**.
See the [R1 implementation and measurements](physics-round2-r1-ode-formulations.md). This follows the original ten stages and their
performance follow-ups. It does not reopen already completed root, interpolation,
ODE, quadrature or spectral engines as if they were absent.

The next priority is **finishing numerical compositions used in the notebooks**.
Interior-point IVPs, coupled highest derivatives, numerical-observable extrema,
fitting and interpolation semantics block useful calculations before another
matrix micro-optimization can help. Keep a separate measured performance track for
large derivatives, ordinary expression matrices and batched numerical work.

## Evidence, reproducibility and limits

- Rechecked all **100 notebook hashes and 100 held-extraction hashes**, covering
  **84 papers**. The earlier extraction has 7,768 input/code cells, but capped
  excerpts and incomplete parsing. Its counts remain presence evidence, not calls.
- Used Wolfbook's immutable reader for **35 targeted source searches across all
  33 notebooks selected by the numerical-head screen**, inspecting the full
  returned **137 code cells**. Matching markdown was excluded from the receipts.
  All search pages were exhausted. This is not an uncapped scan of every cell in
  every notebook; context dependencies and nonstandard numerical code can be missed.
- [Body receipts](physics-numerics-round2-body-evidence.json) record file/cell IDs,
  notebook and converted-source hashes, source lengths, search terms and parser
  warnings. Unknown boxes and parse recoveries matter: a source receipt is not a
  verified AST or a successful translation. No notebook code was executed.
- [Current audit](physics-numerics-round2-audit.json) records **13 small authored
  probes**, current source/native hashes and missing public exports. Twelve probes
  reject the requested capability; the interpolation control returns the documented
  linear value. These are gap observations, not failing regression tests.
- Reproduce the hash/probe part with
  `python tools/audit_numerics_round2.py --output /tmp/numerics-round2-audit.json`.
  The body part requires the recorded Wolfbook searches against the archived files.
  The archive is local/read-only and is not redistributed by this report.
- The shared checkout contained other agents' edits. The audit records source and
  installed-binary identities; it does not claim all inspected files were clean
  at the planning baseline. No new timing or Mathematica numerical run was made
  for this planning unit. Historical benchmarks below retain their original scope.

## What the notebook bodies change in the ranking

Cell numbers refer to the Wolfbook virtual reader and are accompanied by hashes
in the body receipts. They are not raw Mathematica `In[n]` labels.

| Evidence | Actual calculation | Remaining gap / classification |
|---|---|---|
| `2505.10410/Solutions.nb`, cells 3, 7, 8; `2410.17182/QuintFiguresPaper.nb`, cells 7, 12 | 30/50-working-digit cosmological evolution, derived density/equation-of-state functions, constrained extrema and a two-parameter fit | **Confirmed composition gaps:** interior initial point; coupled highest derivatives in some systems; derivative-output aliases; symbolic-only optimizer; missing FindMaximum/FindFit. The fit is linear in its parameters. |
| `2503.21030/Nonminimal_chaotic_vs_Starobinsky_Potential.nb`, cells 9, 12 | Field reparameterization starting at zero over an interval extending to both sides; an algebraic output V alongside a differential unknown | **Confirmed lowering gap:** interior starts and algebraic observables need representation without pretending to support arbitrary DAEs. |
| `2507.18304/RG-flow-Integration_v2.nb`, cells 57, 64 | Coupled RG system, precision controls, stiffness switching, event action and later Higgs flow | **Scoped capability gap:** machine stiff solvers exist; general MP implicit stiffness and robust event machinery do not. Earlier full-source event-predicate ambiguity remains unresolved; do not silently change it. |
| `2509.18273/Kruskal_coord.nb`, cell 1 | FindRoot inside a finite-difference derivative inside NIntegrate | **Optimization/error gap:** implicit inverse differentiation and prepared root continuation can remove many nested solves. Singular inverse derivatives and source/root errors need explicit handling. |
| `2302.06625/2Dstringcosmo_code_arxiv.nb`, cells 32, 35, 37; `2304.13043/2Dcosmo_torus1pt_arxiv.nb`, cells 9, 12, 13 | Nested complex conformal-block integrals, curved domains, contour regulators and sampled-integrand interpolation | **Composition/accuracy gap:** low-dimensional nesting already exists, but full blocks, truncation/regulator convergence, interpolant integration and reusable expensive samples remain unvalidated. |
| `2211.03203/Curvature.nb`, cell 2; `2607.14646/MCVreductions.nb`, cell 291 | Bessel-sum infinite integral; logarithmic endpoint integrals requesting 200 working digits/150-digit goals | **Performance/precision gap:** the validated Curvature reduction is not a full cutoff-500 reproduction. Callback MP quadrature and explicit high-precision Gauss–Kronrod remain limited. Requested digits are not measured accuracy. `%` inputs require predecessor reconstruction. |
| `2409.03006/singresBH.nb`, cells 17, 25, 37, 38 | Oscillatory complex sums with nonlinear phase and hypergeometric weights | **Algorithm gap:** existing fixed sine/cosine weighted quadrature is too narrow to cover these weights automatically. |
| `2403.07051/LorentzianContours.nb`, cell 20 | Simplex-to-cube transformation with its Jacobian, boundary cutoffs and higher-dimensional amplitude integration | **Confirmed API gap:** public nintegrate allows at most three iterators. Higher-dimensional sampling must include cutoff bias and statistical uncertainty. |
| `2201.05621/N1crecursionsNS_Liouvilleb1.nb`, cell 16; qBTZ cells 216, 229 | Tabulated observables, interpolation, then integration or parameter scans | **Semantic gap:** Python defaults to piecewise linear without supplied slopes. Mathematica defaults to higher-order interpolation; automatic cubic reconstruction and exact integration of interpolant pieces are separate deliverables. |
| `2403.07065/MSSS_classicality_check_-_sol_14.nb`, cells 58–66; sol_29 cells 58–74 | Repeated constrained refinement, 30-digit accuracy goals and narrow windows around rounded flux values | **Confirmed scope gap:** nonlinear MP constraints are rejected. Near-integer windows are continuous constraints, not integer feasibility. Precision goals without accurate input do not establish 30 correct digits. |
| `2510.24248/3CharactersHMB.nb`, cell 22 | Extremize a coefficient subject to coefficient positivity and Reduce output | **Candidate bounded optimization gap:** extract the actual linear/nonlinear constraints first. The reader renders an incomplete membership expression here; do not infer the domain or advertise a reproduced global optimum. |
| `2412.02741/HigherMagnonChecks.nb`, cells 10, 20, 32; `2608.26825/Supplementary.nb`, cells 7, 41, 83, 117 | Gram-type mass/anomalous-dimension matrices and ensembles of random-matrix spectra | **Useful performance targets:** batch Hermitian spectra, clustered subspaces and operator products. Sparse generalized extension is an engineering proposal, not a demonstrated call in these cells. |
| `2503.16599/dS1_9vfinal.nb`, cell 33; `2404.12422/ExactVacuaCY3.nb`, cell 192; CY4 cell 149 | Exact involution eigenspaces and monodromy eigendata used symbolically | **Exact/numeric boundary:** equality to −1 and algebraic basis manipulations cannot be replaced by approximate eigenvectors. Reuse exact nullspaces/projectors where justified; coordinate broader exact spectra with the symbolic owner. |
| `2510.12879/periods_and_potentials.nb`, cells 86, 103, 132, 651; `2404.03456/CY3_periods.nb`, cell 75 | Symbolic/nilpotent matrix exponentials inside periods and potentials | **Do not misclassify:** a numerical expm-action API is useful elsewhere but does not supply these symbolic calculations. |
| `2204.03669/Companion_notebook_results_v2.nb`, cells 12, 15, 20, 25, 30; `2412.09487/FSE_IVP_supp.nb`, cells 8, 20 | Two-dimensional finite-difference residual relaxation via NDSolve; hand-written spatial-lattice RK4 evolution and elliptic root initialization | **Discrete-operator gap:** finite differences, boundary conditions, sparse residuals and invariant/mesh checks matter. Merely wrapping NDSolve or accelerating FindRoot does not reproduce the calculation. |

The new body review finds **FindFit in both Solutions and QuintFiguresPaper**;
the earlier parsed/capped evidence named only Solutions. Conversely, context names
such as ``NDSolve`FiniteDifferenceDerivative`` are not themselves calls to NDSolve.
The companion cells also contain actual NDSolve residual evolution, established
by inspecting the body. Preserve that distinction in future automated counting.

## Ordered implementation units

Each unit ends with its own code/tests, public reference updates, algorithm and
software credits, benchmark artifacts, limitations and **commit**. No stage is
complete merely because its API name exists. Sizes below are proposed benchmark
fixtures and budgets, not new performance results or delivery-time estimates.

### R1 — Make source ODE formulations usable

**Implemented, 27 October 2026.** See the [R1 report](physics-round2-r1-ode-formulations.md) for the tested subset, limits and raw benchmarks.

**Priority P0; medium scope; first implementation.** Work in ode_equations,
ode_script and the existing solution adapters.

- Add an explicit initial time inside the interval: integrate independently left
  and right, join at the initial point, retain branch-specific termination/domain
  and event records. Specify event direction in integration order on each branch.
- Normalize requested outputs such as `{H(t),phi(t),phi'(t)}` into unknown functions
  plus output selections. Support explicit algebraic observables without promoting
  them to differential unknowns.
- Lower a nonsingular system linear in the highest derivatives, including the
  small state-dependent mass matrix in the cosmology equations. Use solves and
  singularity/conditioning checks, not unchecked symbolic division or B inverse.
  Singular mass matrices and general index reduction remain explicitly unsupported.
- Preserve numerical source precision, initial-point singularity diagnostics,
  cancellation and actual solution domains through substitutions.

**Acceptance:** oscillator/decay with an interior initial point; left/right event
stops; nonlinear 2×2 mass matrix with a known singular boundary; derivative output
aliases; source-derived cosmology formulation at 15/30/50 digits. Compare residuals
and independent left/right reference runs before timing. The source's full
trajectory remains a separate validated-workflow claim.

### R2 — Numerical observables, interpolation and fitting

**Implemented, 27 October 2026.** See the [R2 report](physics-round2-r2-observables.md) for fitting, estimated-curvature contracts, interpolation conventions, workflow validation and the remaining Mathematica performance gap.

**Priority P0; medium scope; depends on R1 for cosmology fixture.** Extend the
NumericFunction/ODEExpression protocol, optimization adapters and interpolation.

- Permit numeric callbacks/solution observables with supplied derivatives or
  explicitly labeled numerical derivatives; provide FindMaximum by a sign-aware
  adapter, including correct stability classification and constraints.
- Implement linear-in-parameter fitting with QR/SVD, then bounded nonlinear least
  squares through the existing SciPy backend. Return residuals, rank/conditioning,
  derivative provenance and local-convergence status. Do not invent statistical
  confidence intervals from deterministic ODE interpolation errors.
- Add declared interpolation order/method: automatic cubic construction, Hermite
  with supplied slopes, and shape-preserving interpolation where appropriate.
  Preserve current Python defaults unless a documented API change is chosen;
  make Mathematica conversion semantics explicit. Add piecewise-polynomial
  integration, derivative consistency and a source/interpolation error ledger.

**Acceptance:** the observed `w0+wa*(1-a)` fit; rank-deficient data; nonuniform knots;
monotone/complex data; ODE-derived extrema on bounded domains; source refinement
before optimizer-tolerance refinement. Test 16/256/4096 samples and 15/50 digits
where supported. A black-box Hessian estimate must not silently inherit exact
symbolic curvature guarantees. References: SciPy fitting/interpolation in the
[literature ledger](physics-numerics-round2-literature.md).

### R3 — General MP stiffness and stronger event detection

**Partially implemented, 27 October 2026:** [R3a polynomial events](physics-r3-events.md) supplies bounded within-step root isolation with explicit fallback metadata. General MP stiffness, solver selection and the stiff acceptance matrix below remain R3b work.

**Priority P1; high scope; R1 first.** Preserve existing machine Radau/BDF and exact
finite-lift Exponential routes. Prototype an MP Rosenbrock/W or SDIRK route; choose
only after a work/precision study. Reuse Jacobians and factors under explicit
validity rules, with residual checks and fallback after failed refinement.

Add stiffness diagnostics rather than mapping every MP stiff request to Taylor.
For supported polynomial event expansions, investigate within-step root isolation;
retain declared limitations for arbitrary event callbacks, tangencies and resets.
Benchmark native coefficient recurrence/heyoka as an optional alternative for
nonstiff ensembles, not as a substitute for a general implicit solver.

**Acceptance:** nonlinear stiff systems without a finite polynomial lift, stiffness
ratios 10²–10⁸, 2/20/100 states, 30/50/80 digits; RG/Higgs reduced equations with
independent residual and observable refinement. Event tests include two crossings
inside a step, grazing roots, direction and initial-root behavior. References
L4/L6. A low-order novel method must beat established alternatives at equal error,
not only at loose tolerances.

### R4 — Sensitivities, BVP collocation and parameter continuation

**Priority P1; high scope; R1/R2, then R3 for MP stiff cases.** Add forward
variational equations for selected parameters and initial data, followed by
sensitivity-based shooting Jacobians. Reuse prepared RHS/Jacobian graphs and keep
per-solve states separate. Start with smooth intervals; include event-time/reset
sensitivity terms or reject those derivatives explicitly.

Expose a machine collocation BVP using SciPy before implementing a new MP method.
Compare defect-controlled MIRK/FIRK as the MP candidate. Add bounded pseudo-arclength
continuation when simple parameter stepping fails near folds; record branches,
residuals and correction failures. Adjoint sensitivities are a later choice for
many parameters/few observables, not an automatic first step.

**Acceptance:** unstable shooting problem, boundary layer, normalized mode,
Bratu fold and source-inspired parameter scan; 20/100/500 mesh points, 1/4/20
parameters; check boundary residual, interior defect and mesh/precision refinement.
Compare complete shooting/collocation cost including Jacobians. References L5,
L6, L9. Do not silently replace full final stability spectra with a few Ritz modes.

### R5 — Accurate expensive one-dimensional and nested observables

**Priority P1; medium-to-high scope; can follow R2 independently of R3.**

- Profile callback conversion, rule/node construction, special functions and
  nesting separately. Bound precision-keyed reusable rule/preparation caches;
  avoid unbounded caching of parameter-dependent answers.
- In the inverse-root integral, use implicit differentiation `dT/dr=1/(dr/dT)`
  on a verified branch, with warm starts/continuation and derivative conditioning.
  Near a zero derivative, split/reparameterize or fail explicitly.
- Prototype L1 Levin–Clenshaw–Curtis for an explicit supported oscillatory class.
  Compare ordinary/tanh–sinh/Arb rules where applicable. Treat stationary points,
  Bessel endpoints and infinite tails separately.
- Reconstruct preceding inputs for `%`-based high-precision examples; separate
  quadrature error from block cutoff, interpolation, contour regulator and tails.

**Acceptance:** 50/80/150-digit endpoint-log integrals; nonlinear-phase controls;
Curvature cutoff 40/80/120 and a resource-bounded progression toward 500; Kruskal
inverse integral with independent branch/refinement checks; one non-leading
conformal-block observable once definitions are available. L2 is a later two-D
experiment, not part of the first Levin release. Retain explicit unsupported
Method diagnostics rather than silently substituting an unrelated method.

### R6 — Higher-dimensional integration and batched evaluation

**Priority P1; medium scope; R2/R5 contracts first.** Introduce an explicit
statistical integration result for randomized QMC beyond three dimensions.
Use existing SciPy Sobol/QMC first; compare median lattice rules inspired by L7.
Retain deterministic low-dimensional cubature. Batch many points through the
native evaluator; bound temporary memory, preserve operand/point order and
separate per-output from per-point sharing.

**Acceptance:** authored simplex-to-cube Lorentzian-type domains in 4/6/10
variables with checked Jacobians, boundary cutoffs and known controls; independent
randomizations, fixed recorded seeds, empirical interval calibration and difficult
peak/cancellation controls. Sweep batches 32/256/4096. GPU/WolfNum is optional
only after an available backend passes the same domain/precision checks and wins
including transfer, synchronization, compilation and output conversion. No GPU
speedup or availability is established by this review.

### R7 — Spectral workflows and matrix actions

**Priority P1; medium scope; independent after baseline fixtures.**

- Extend sparse generalized Hermitian-definite spectra using existing SciPy
  facilities, retaining mass-matrix assumptions, original-pencil residuals,
  orthogonality, partial convergence and singular-pencil rejection.
- Add operator-based products, reusable factorizations for a fixed operator/shift,
  and batched Hermitian spectra where the public output contract permits them.
  Benchmark PRIMME for clustered/interior cases before adding a dependency.
- Expose a separately named matrix-exponential action with dense/independent
  residual controls. Keep exact nilpotent exponentials on the symbolic path.
- Add exact involution-eigenspace workflow fixtures using existing nullspaces or
  proven projectors; coordinate general exact Eigensystem work with its owner.

**Acceptance:** 128/512/1024 dense matrices, 1024/8192/32768 sparse operators under
an explicit memory limit; repeated/clustered/soft modes, nearly singular B and
non-normal action tests. Numeric subspaces are compared by projectors, not arbitrary
basis-vector signs. Polynomial/nonlinear QNM pencils and certified MP generalized
spectra stay separate until concrete fixtures justify them. References L8, SciPy
and the SLEPc discussion in the ledger.

### R8 — Derivative preparation and ordinary matrix-output performance

**Priority P1 performance track; medium-to-high scope.** Latest native interpreter
work already cuts general dense preparation substantially. Remaining work is
shared dense construction, nonlinear derivative evaluation, and ordinary Expr
materialization. Do not repeat cache-size changes or claim another new reverse AD
engine: dependency-selected native reverse differentiation already exists.

First profile proof/assembly of exact quadratic structure against repeated
symbolic differentiation. Then prototype reusable JVP/VJP/HVP plans for smooth
supported numeric expressions, with MP/branch fallbacks. Apply L3 coloring only
to conservative sparse patterns, preserving every structural nonzero. Add
permuted sparse/lattice objectives and nonlinear controls to avoid tuning only a
shared quadratic. Preserve all final curvature checks or introduce a separately
named partial-report API.

For ordinary exact Dot, profile packing, FLINT arithmetic, atom interning,
Python wrapper construction and destruction separately. Compare `compact=False`
with explicitly unpacked Mathematica results; `Normal` alone does not establish
unpacked storage. Coordinate edits to core expression code with its owner.

**Acceptance:** first/warm 20/100/200/400/600 dense objectives, structured systems
through 8192, and exact products 128–2048 where memory permits. Include rational,
large-integer, zero-factor, negative-mode, constrained and 50/80-digit cases.
Require exact/independent derivatives and actual retained/RSS memory reporting.
Historical [ordinary Dot](physics-stage3-normal-performance.md) and [machine-program](physics-machine-program.md)
measurements are baselines to refresh, not newly reproduced results.

### R9 — Constrained precision and bounded optimization classes

**Priority P2; high scope; R2/R8 first.** Separate three deliverables: explicit
LP/convex-QP adapters; labeled heuristic multistart/global candidates; and MP
nonlinear local constraints. Use SciPy/HiGHS for the first subset with primal/dual
checks and explicit mathematical scope. Use RipQP as a mixed-precision QP reference,
not a ready-made nonlinear MP solver. Prototype MP KKT/SQP or interior-point
refinement only after fixing feasibility, multiplier and Lagrangian-Hessian
contracts. Compare Ipopt separately for machine constrained problems.

**Acceptance:** coefficient-positivity LP, infeasible/unbounded/rank-deficient
controls, convex QP, and a reduced flux-vacuum problem at 15/50/80 digits. Check
feasibility and complementarity independently, with scaled variables and active
bounds. Narrow near-integer windows must not be labeled integer solutions;
integer feasibility and general global optimality remain separate claims.
Incomplete notebook membership syntax must be resolved from source before a
specific character-bound reproduction is accepted.

### R10 — Discrete physics operators and integrated release gate

**Priority P2; high scope; depends on R3/R6/R7/R8 as applicable.** Build a bounded
operator layer for the actual finite-difference/lattice tasks: grid/spacing,
periodic or antiperiodic boundary conventions, derivative application and sparse
residual/Jacobian assembly. Start with authored method-of-lines and residual
relaxation fixtures; avoid claiming a general PDE/FEM/DAE solver. Compare existing
stiff integration with IMEX/exponential actions when a validated operator split
exists. Structure-preserving long-time methods require a demonstrated Hamiltonian
split and invariant checks. Tensor-train truncation remains deferred.

Release the round through small source-derived **mathematical workflow** fixtures:
cosmology evolution → observable → extrema/fit; root inverse → derivative → integral;
mode problem → normalization/residual → parameter scan; lattice evolution →
invariants/mesh convergence. Keep downloaded notebooks read-only. Report which
original definitions/data/options remain missing, and distinguish reduced,
source-derived and full-parameter-point results. Re-audit all 13 current probes;
retain explicit rejection for capabilities deliberately deferred.

## Benchmark and release rules for every unit

Freeze parent/new source and native builds; use sequential, alternating/balanced
runs and retain raw samples, versions, threads and machine metadata. Separate cold
preparation, warm execution and end-to-end composition. Report medians and spread,
including regressions and failed cases. No lower tolerance, smaller basis, missing
curvature report or changed output representation may be hidden in a speed ratio.

Compare authored equivalent calculations with Mathematica through Wolfbook on an
existing kernel, without running downloaded notebooks. Match numerical error,
precision of inputs, boundary/branch conventions and outputs; publish unavoidable
workflow differences. Test ordinary result construction as well as compact output.
For algorithms lacking a native Mathematica counterpart, use a documented public
workflow and an independent analytic/high-precision control.

Use 15/30/50/80 digits routinely and 150 digits for the selected endpoint integral;
measure achieved error, not just requested precision. Keep estimated, statistical,
truncation and certified errors distinct. Exercise cancellation, partial results,
cache eviction, changed parameters/assumptions, precision transitions and threads.
A speed optimization should show a stable improvement on its intended workload
without material regressions in controls; set numerical thresholds per fixture
before tuning. Record a bounded memory/time budget for every large case.

Every stage updates the [literature/attribution ledger](physics-numerics-round2-literature.md),
public reference/guide and [credits](numerical-methods-credits.md), then commits
only its own tested changes. Proposed project reuse remains marked proposed until
its exact revision, license notices, implementation files and validation evidence
are recorded.

## Immediate next unit

Implement **R3b**: compare a general multiprecision implicit stiff method against
existing machine Radau/BDF and the supported Taylor/exponential routes, with explicit stiffness diagnostics and reduced RG/Higgs controls.
[R3a](physics-r3-events.md) now supplies bounded polynomial event detection; it
does not satisfy the general stiff-solver acceptance matrix. R2 now closes
the short cosmology solve → observable → bounded maximum/linear fit composition,
with source refinement and explicit uncertainty limits. Its new fitting and
interpolation APIs still trail Mathematica on the measured scaling fixtures;
[batched design evaluation and cheaper polynomial/result preparation](physics-r2-performance.md)
are now measured and implemented through 16384 samples. Native MP thin-factor
backends and further native residual/output preparation remain candidates.
