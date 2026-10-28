# Next numerical round: notebook workflows, missing capabilities and performance

27 October 2026. Original audit baseline: **`30dc40e`**; execution-plan revision at **`489d582`**. Status: **R1–R2 implemented and validated; R3a polynomial events implemented; D1/R3b.1 method study delivered; D2/R3b.2 opt-in real MP Radau is implemented with bounded validation; D3 smooth sensitivities, shooting Jacobians and declared inverse branches are implemented; broader RG/Higgs acceptance, automatic stiff switching, event/reset derivatives and D5–D10 remain open; D4a collocation and bounded D4b machine continuation are delivered**.
See the [R1 implementation and measurements](physics-round2-r1-ode-formulations.md). This follows the original ten stages and their
performance follow-ups. It does not reopen already completed root, interpolation,
ODE, quadrature or spectral engines as if they were absent.

The next priority is **general MP stiffness, reliable parameter scans and expensive
observables**. R1/R2 already delivered the bounded interior-IVP, mass-matrix,
observable-extremum, fitting and interpolation contracts; R3a added bounded
polynomial event isolation. Full source workflows still need validation. The
[next ten delivery stages](#next-ten-delivery-stages-after-r3a) below turn the
remaining R3–R10 contracts into smaller implementation and decision units.
Performance remains a measured track throughout, including ordinary expressions
and full numerical outputs, rather than an excuse to postpone capability gaps.

## Evidence, reproducibility and limits

The counts below describe the original audit. D1 now has a separate
[fresh hash/probe artifact](../../tests/benchmarks/physics_r3b_gap_audit.json): six
bounded result checks pass, six probes remain rejected, and default interpolation
is semantically different. Current implementation status comes from the linked
committed reports. The solver, BVP and QMC primary documentation was rechecked
for the execution plan; fresh D1 numerical results are confined to its linked
report and raw artifacts.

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
- [Original audit](physics-numerics-round2-audit.json) records **13 small authored
  probes**, then-current source/native hashes and missing public exports. At that
  baseline twelve rejected the request; the interpolation control returned a linear
  value. This is historical evidence, not the current failure count. D1 has rerun
  and classified these probes after R1/R2/R3a in a new artifact.
- Reproduce the hash/probe part with
  `python tools/audit_numerics_round2.py --output /tmp/numerics-round2-audit.json`.
  The body part requires the recorded Wolfbook searches against the archived files.
  The archive is local/read-only and is not redistributed by this report.
- The shared checkout contained other agents' edits. The audit records source and
  installed-binary identities; it does not claim all inspected files were clean
  at the planning baseline. No new timing or Mathematica numerical run was made
  for this planning unit. Historical benchmarks below retain their original scope.

## What the notebook bodies change in the ranking

The cells below are original source evidence; the status column is reconciled
with R1/R2/R3a where a capability has since landed. This revision did not repeat
the notebook-body scan. Cell numbers refer to the Wolfbook virtual reader and are accompanied by hashes
in the body receipts. They are not raw Mathematica `In[n]` labels.

| Evidence | Actual calculation | Remaining gap / classification |
|---|---|---|
| `2505.10410/Solutions.nb`, cells 3, 7, 8; `2410.17182/QuintFiguresPaper.nb`, cells 7, 12 | 30/50-working-digit cosmological evolution, derived density/equation-of-state functions, constrained extrema and a two-parameter fit | **R1/R2 delivered a bounded composition:** interior starts, checked mass matrices, derivative outputs, numerical extrema and SVD fitting. Reduced cosmology is validated; the full published trajectory/grid and source-error propagation remain open. |
| `2503.21030/Nonminimal_chaotic_vs_Starobinsky_Potential.nb`, cells 9, 12 | Field reparameterization starting at zero over an interval extending to both sides; an algebraic output V alongside a differential unknown | **R1 delivered:** interior starts and explicit acyclic algebraic observables. Validate this particular source composition separately; implicit algebraic constraints/general DAEs remain unsupported. |
| `2507.18304/RG-flow-Integration_v2.nb`, cells 57, 64 | Coupled RG system, precision controls, stiffness switching, event action and later Higgs flow | **Partial R3:** machine stiff solvers and bounded polynomial events exist; general MP implicit stiffness, arbitrary event actions and resets remain open. Earlier full-source event-predicate ambiguity remains unresolved; do not silently change it. |
| `2509.18273/Kruskal_coord.nb`, cell 1 | FindRoot inside a finite-difference derivative inside NIntegrate | **Optimization/error gap:** implicit inverse differentiation and prepared root continuation can remove many nested solves. Singular inverse derivatives and source/root errors need explicit handling. |
| `2302.06625/2Dstringcosmo_code_arxiv.nb`, cells 32, 35, 37; `2304.13043/2Dcosmo_torus1pt_arxiv.nb`, cells 9, 12, 13 | Nested complex conformal-block integrals, curved domains, contour regulators and sampled-integrand interpolation | **Composition/accuracy gap:** low-dimensional nesting already exists, but full blocks, truncation/regulator convergence, interpolant integration and reusable expensive samples remain unvalidated. |
| `2211.03203/Curvature.nb`, cell 2; `2607.14646/MCVreductions.nb`, cell 291 | Bessel-sum infinite integral; logarithmic endpoint integrals requesting 200 working digits/150-digit goals | **Performance/precision gap:** the validated Curvature reduction is not a full cutoff-500 reproduction. Callback MP quadrature and explicit high-precision Gauss–Kronrod remain limited. Requested digits are not measured accuracy. `%` inputs require predecessor reconstruction. |
| `2409.03006/singresBH.nb`, cells 17, 25, 37, 38 | Oscillatory complex sums with nonlinear phase and hypergeometric weights | **Algorithm gap:** existing fixed sine/cosine weighted quadrature is too narrow to cover these weights automatically. |
| `2403.07051/LorentzianContours.nb`, cell 20 | Simplex-to-cube transformation with its Jacobian, boundary cutoffs and higher-dimensional amplitude integration | **Confirmed API gap:** public nintegrate allows at most three iterators. Higher-dimensional sampling must include cutoff bias and statistical uncertainty. |
| `2201.05621/N1crecursionsNS_Liouvilleb1.nb`, cell 16; qBTZ cells 216, 229 | Tabulated observables, interpolation, then integration or parameter scans | **R2 delivered:** explicit local-cubic/cubic/PCHIP methods and analytic piece integration; Python retains its linear default and converted Interpolation uses the tested local-cubic subset. Full tabulated-source compositions and approximation-error estimates remain open. |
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

## Next ten delivery stages after R3a

This is the execution order from `489d582`, not a renumbering of the original
completed ten stages. D labels name delivery units; R labels below retain their
capability contracts. This plan covers the physics/numerical workstream and its
project-wide interfaces. Core symbolic, neural, graphics/layout and packaging
work remain with their existing owners; uncommitted work is not a delivered dependency.

### Current baseline and unresolved priorities

| Delivered | Evidence | Remaining consequence |
|---|---|---|
| R1 ODE formulation/composition | `ff00e8b`, [report](physics-round2-r1-ode-formulations.md) | General DAEs and full source trajectories are outside the tested subset. |
| R2 extrema, fits, interpolation | `48768f6`, [report](physics-round2-r2-observables.md) | Nonlinear MP fitting/constraints and general uncertainty propagation remain open. |
| R2 performance follow-up | `4cb3577`, [measurements](physics-r2-performance.md) | Machine fits/interpolation improved, but every measured R2 row still trailed Mathematica; MP/native preparation remains a target. |
| R3a polynomial events | `489d582`, [measurements](physics-r3-events.md) | General MP stiffness is absent. State-polynomial isolation requires Taylor; callbacks and unresolved clusters may use signs. Nonlinear grazing remains costly. |

The latest numerical regression run contains 287 passing targeted tests. That is
not a whole-project release result, proof of full notebook reproduction, or a
performance guarantee for other numerical problems.

| Stage / priority | Deliverable and bounded commits | Dependencies | Completion evidence |
|---|---|---|---|
| **D1 / P0 — MP stiff-method decision** (R3b.1), [delivered](physics-r3b-method-study.md) | Refresh the 13 gap probes; freeze a stiff fixture suite; compare two serious MP candidates; publish a method decision, rejected alternatives and costs. Research/benchmark commit first. | Current R1/R3a contracts; existing machine and Taylor baselines. | Independent error/residual controls, work/precision curves and documented native/MP backend availability. A prototype is not a production solver. |
| **D2 / P0 — Production MP stiff IVPs** (R3b.2; bounded opt-in backend delivered) | Explicit method, bounded Newton/stage solves, Jacobian/factor reuse, dense output, counters and failure domains; then reduced RG/Higgs workflow and carefully gated automatic selection. Separate implementation and validation commits. | D1 chooses a viable method. | Stiff/nonstiff controls, precision refinement, original-equation defects, event behavior and resource limits. No default dispatch change merely because a method exists. |
| **D3 / P1 — Derivatives of solved quantities** (R4a + R5 inverse branch; smooth subset delivered) | Forward parameter/initial-state sensitivities; sensitivity-based shooting Jacobians; prepared inverse-root branches with implicit derivatives. First smooth problems, then explicitly supported event-time sensitivities. | Existing ODE/root engines; D2 only for stiff MP cases. | Independent perturbation checks at refined precision, 1/4/20 parameters, branch/singularity detection. Reject grazing/reset derivatives unless justified. |
| **D4 / P1 — BVPs and continuation** (R4b) | Machine collocation adapter, normalized modes and boundary layers; then pseudo-arclength correction through a Bratu fold. Select an MP collocation method in a separate study. | D3 for efficient shooting; machine collocation can proceed independently of D2. | Boundary residuals, interior defects and 20/100/500-point mesh refinement. Preserve branch identity and report correction failure. |
| **D5 / P1 — Expensive precision integrals** (R5) | Bounded reusable quadrature preparation; inverse-root integral using D3; one-dimensional Levin prototype and selected high-precision/nested source observables. Separate established-rule improvements from a new oscillatory method. | D3 for inverse differentiation; R2 interpolants already available. | Endpoint/log/oscillatory controls at 50/80/150 digits; branch checks; cutoff/regulator/tail refinement. No speed ratio hides a smaller sum or changed contour. |
| **D6 / P1 — Higher-dimensional sampling** (R6) | Statistical-result API, randomized QMC beyond three dimensions, native batch evaluation; optional GPU experiment after CPU correctness/scaling. | Declared error/result contracts; D5 preprocessing where singularities require it. | 4/6/10-dimensional transformed controls; Jacobians, seeds, independent scrambles and coverage checks; batches 32/256/4096. Statistical intervals remain distinct from certified bounds. |
| **D7 / P1 — Operators and spectral calculations** (R7) | Generalized sparse Hermitian-definite adapter, fixed-shift factor reuse, operator products, matrix-exponential actions and batch spectra. Exact projector fixtures use existing exact engines. | Existing spectral/residual APIs; core interface agreement for any new exact engine. | Dense 128/512/1024 and sparse 1024/8192/32768 within memory caps; original-pencil residuals, subspace/projector checks and partial convergence. |
| **D8 / P1 — Native performance consolidation** (R8 + R2 follow-ups) | Prepared fit/residual pipeline and MP factor comparison; JVP/VJP/HVP plans and conservative sparse coloring; ordinary Expr Dot allocation/materialization work with the core owner. Land independently measurable changes. | Profiles from preceding stages; stable interfaces to core expression storage. | Frozen parent/new and Mathematica work/error comparisons with full outputs. Dense derivative and large-matrix controls below; correctness, peak RSS and regressions reported. |
| **D9 / P2 — Bounded constrained optimization** (R9) | LP/convex-QP adapters first; then MP local feasibility/KKT refinement for a reduced flux-vacuum problem. Heuristic global search remains separately labeled. | Existing R2 optimization; D8 derivative plans where beneficial. | Infeasible/unbounded/rank-deficient controls, feasibility/complementarity and multiplier checks at 15/50/80 digits. No continuous window becomes an integer-feasibility claim. |
| **D10 / P2 — Discrete physics and release** (R10) | Bounded lattice/finite-difference operators, boundary conventions and sparse residuals; then complete source-derived compositions and compatibility/release audit. | D2/D6/D7/D8 as each fixture requires; packaging owner handles distribution changes. | Mesh/invariant convergence, workflow outputs, refreshed gap matrix, API/converter/help consistency and a reproducible release manifest. General PDE/FEM/DAE support is not implied. |

### First implementation packet: D1

**Delivered as a bounded research study:** [methods, measurements and decision](physics-r3b-method-study.md).
Radau9 passes the two-state 30-digit smoke error gate; the 27-case dimension/precision
sweep records higher-precision target misses. No production MP method is exposed.
The requirements below remain the study contract, not a general stiff-solver claim.

1. **Freeze evidence.** Record committed source, native binary, dependency versions,
   hardware and threads. Re-run the original probes into a new dated artifact,
   categorizing delivered, still rejected, semantically different and unverified.
   Preserve the notebook hashes/cell receipts; do not run downloaded notebooks.
2. **Define correctness before timing.** Use a nonlinear stiff problem without a
   finite polynomial lift, a manufactured slow-manifold problem with a known
   trajectory, a boundary-layer/transient problem, a nonstiff control and a small
   source-derived RG/Higgs reduction. Record the reduction's assumptions and
   missing original definitions. Stiffness parameters alone are not a measured
   Jacobian spectral ratio; distinguish them in results.
3. **Choose challengers deliberately.** Prototype one Rosenbrock/W or ESDIRK
   candidate and one high-order collocation or implicit-extrapolation candidate.
   Do not commit to a low-order method solely because its coefficients are easy
   to implement. Existing machine Radau/BDF and MP Taylor are controls, not MP
   implicit implementations. Inspect coefficients, dense output and linear solves
   for genuine arbitrary-precision arithmetic; never widen binary64 coefficients
   and claim full MP order. [SciML's solver catalogue](https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/)
   lists these families and their different accuracy regimes; it does not establish
   WolfSymb performance or make a wrapped Fortran solver arbitrary precision.
4. **Expand only after smoke correctness.** Start at 2 states/30 digits and two
   stiffness settings; then sweep 2/20/100 states, 30/50/80 digits and stiffness
   parameters 10²/10⁵/10⁸. Proposed scaled solution-error targets are 1e-20/1e-35/
   1e-60 respectively on well-conditioned analytic controls; record conditioning
   and redefine a target explicitly before timing if a fixture cannot support it.
   Measure off-mesh dense error, not just endpoints. Set tolerances empirically to
   compare methods at matched achieved error, not identical option values.
5. **Decision commit.** Include stage/Jacobian/factor counts, reuse validity,
   rejected-step/Newton failure rates, memory, cold/warm costs and mathematical
   limitations. Select the method only where evidence supports it. After two
   bounded prototype rounds without a viable candidate, publish the negative
   result, leave general MP stiffness explicitly unsupported and schedule an
   independent D3/D4 machine unit. D1 completion never marks R3b complete.

### D2 contract that D1 must design for

A factorization is reusable only for the same represented iteration matrix and
precision. A changed Jacobian, step coefficient or precision invalidates it unless
an explicitly tested modified-Newton policy applies; every accepted solve must
pass a scaled residual check. Failed refinement triggers rebuild/retry or a
bounded failure, not a successful step. Keep tolerances, actual endpoint/domain,
accepted/rejected steps, evaluations, Newton failures and backend selection visible.

Dense output must have a validated accuracy contract. Preserve R3a's explicit
fallback diagnostics when a new dense backend cannot support polynomial events;
never infer all-roots detection from endpoint accuracy. Event resets, general
DAE index reduction and adjoint sensitivities are separate later capabilities.
Stiffness warnings are diagnostics with evidence, not a theorem. Automatic method
switching needs independent tests of state transfer, dense continuity, counters,
precision and repeated switching before it becomes a default.

### Scheduling, performance and stop rules

D1 → D2 is the immediate capability sequence. D3/D4 smooth or machine subsets,
D5 ordinary quadrature preparation and D7 adapters can be scheduled without
waiting for general MP stiffness. D8 is also a continuing performance queue:
profile after each capability release and take one bounded experiment when a
measured bottleneck warrants it; do not postpone all speed work until stage eight.
No calendar promises are assigned before D1 establishes the cost of the MP route.

For the next performance packet, rank by end-to-end time saved in a source-derived
workflow, then by frequency and implementation risk: R2 design/residual packing
and MP factorization; R3a high-degree event composition; derivative preparation;
ordinary Dot construction. This is a provisional profile queue, not a new claim
that one component always dominates. Keep dense derivative sizes 20–600,
structured systems through 8192, fits through at least 16384 samples with both
few and many parameters, and exact products 128–2048 where memory permits.

Proposed default experiment caps: **60 seconds and 1 GiB per smoke case**;
**10 minutes and 4 GiB per explicitly selected scale case**. Check the machine's
available memory first and lower caps on a busy shared host. Record timeout/OOM
or a cap-based omission as such, never as convergence or a passing large case.
These are benchmark stop limits, not a change to library API limits. Tests and
benchmarks run sequentially when competing for the same CPU/GPU resources.

Beating Mathematica remains the performance objective. A new feature can still
be useful while slower, but it must not be advertised as faster. An optimization
changes default dispatch only after two balanced parent/new runs show a stable
benefit on its intended workload and controls pass; investigate regressions above
10% outside observed timing noise, or retain the old path. Ratios require matching
achieved error, root/event counts and complete requested outputs. Missing events,
partial spectra, hidden packing, reduced precision and unmaterialized residuals
invalidate a comparison. GPU/WolfNum availability must be checked at experiment
time; include transfer, compilation, synchronization and result conversion.

Prefer existing dependencies for the first bounded adapters:
[SciPy solve_bvp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html)
for machine two-point collocation and
[SciPy qmc_quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.qmc_quad.html)
for independent randomized estimates (explicitly choose Sobol when desired; the
current default engine is Halton). New optional backends require recorded versions,
license/NOTICE review, clean fallback and a demonstrated benefit. Packages in the
[literature ledger](physics-numerics-round2-literature.md) remain candidates until
integrated and measured; do not credit an unimplemented method as delivered.

### Project interfaces and the end of every stage

- **Core symbolic owner:** agree on exact coefficient/root views, native prepared
  evaluation and expression-output construction before edits in shared C++/API
  code. Keep mathematical assumptions, source precision and ordinary outputs intact.
- **Neural owner:** optional simplification may consume stable APIs; numerical
  correctness must not depend on a heuristic rewrite or uncommitted neural work.
- **Graphics/layout owner:** reuse plotting/result adapters for residual, convergence
  and work/precision reports. Numerical results must remain usable without a UI.
- **Packaging/CI owner:** hand over optional dependency/version requirements and
  clean-checkout test commands; do not change their files as part of this plan.

Each implementation unit ends with its scoped regression tests, executed reference
examples, fresh equivalent Mathematica/independent controls, raw benchmark samples,
source/native identities, explicit unsupported regimes, public docs and author/
software credits **in the same commit**. Commit only owned changes and preserve
other work. A research-only unit ends with a reproducible decision artifact and
clearly labeled proposals; it does not require invented implementation tests.
The final release aggregates those gates and re-audits workflows, rather than
using a passing targeted suite as a substitute for a full integration check.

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
R3a has delivered bounded polynomial root isolation; retain its declared fallback
limits for arbitrary callbacks, unsupported dense output and unresolved clusters.
General resets remain unimplemented.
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

D1 / R3b.1 is delivered as a [bounded method study](physics-r3b-method-study.md).
Next is **D2 / R3b.2**: an adaptive Radau experiment followed by production
integration only after the accuracy, dense-output and scaling gates pass. The
fixed-work sweep did not meet the 50/80-digit error targets. Do not choose a production
method before the MP accuracy/cost evidence exists.
[R3a](physics-r3-events.md) now supplies bounded polynomial event detection; it
does not satisfy the general stiff-solver acceptance matrix. R2 now closes
the short cosmology solve → observable → bounded maximum/linear fit composition,
with source refinement and explicit uncertainty limits. Its new fitting and
interpolation APIs still trail Mathematica on the measured scaling fixtures;
[batched design evaluation and cheaper polynomial/result preparation](physics-r2-performance.md)
are now measured and implemented through 16384 samples. Native MP thin-factor
backends and further native residual/output preparation remain candidates.


## D2 delivery — 27 October 2026

[Implementation, validation and limits](physics-r3b-adaptive.md): explicit real
MP Radau now supplies reusable dense solutions, residual-checked bounded Newton,
Jacobian/factor reuse, counters, partial domains, event fallback diagnostics and
source-derived two/twenty-state RG controls. Implementation baseline `0ebf812`
and a separate optimization/validation commit preserve D1's delivery sequence.
Public help/reference and method/source credits are updated together.

Automatic method selection remains unchanged. General sparse/large coupled MP
systems, state-event resets, full RG/Higgs reproduction and automatic switching
are not promoted by these controls. A coupled stage matrix has a 256-row guard;
large diagonal state families follow a separate bounded path. See the report
for achieved accuracy, Mathematica comparisons, resource limits and remaining
performance gaps. This closes the bounded explicit backend unit, not every R3b
acceptance ambition.

Next: D3 smooth forward sensitivities (parameters/initial data), independent
refined finite-perturbation checks, then sensitivity-based shooting. Keep event
time derivatives, grazing/reset cases and adjoints outside the first contract.
Large coupled MP acceleration is a measured follow-up, not a default dispatch
change or a reason to block the independent smooth D3 subset.


## D3 delivery — 27 October 2026

[Report and measurements](physics-d3-sensitivities.md): first forward parameter
and initial-state sensitivities, dense sensitivity queries, single/multiple
shooting chain-rule Jacobians, and caller-declared monotone scalar inverse
branches with implicit derivatives are implemented. The augmented states
participate in error control. Work/domain/precision limits remain explicit.

Validation includes 1/4/20 parameters, independent 70-digit perturbations,
nonlinear and coupled flows, reverse integration, normalized Dirichlet modes,
unstable-shooting rejection and inverse-function quadrature. Cold and repeated
warm Python controls and independent Mathematica controls record achieved
errors and resource limits. This implements the smooth D3 contract; event-time,
reset/grazing sensitivities, adjoints and global branch certificates remain open.

Next is D4 machine boundary-value collocation, using the existing SciPy optional
backend with boundary/interior residual checks, followed by mesh refinement and
pseudo-arclength continuation. MP collocation needs its own method study.
The measured D2/D3 MP and large coupled preparation costs remain optimization
workstreams; no automatic method promotion follows from these deliveries.


D3 optimization follow-up: [dense Taylor evaluation](physics-d3-sensitivities.md#dense-taylor-optimization-follow-up--27-october-2026)
now uses prepared native polynomial tables for repeated MP queries and specializes
constant Taylor factors. The 20-parameter MP workload improves 2.72x; all measured
accuracy targets pass. Mathematica remains faster. Remaining optimization work
includes coefficient convolutions/output conversion and D2 coupled factorization;
D4's capability scope above is unchanged.


## Next-round priority update — 27 October 2026

The [live calculations and numerical physics plan](physics-next-round-plan.md)
sets the next execution order after `d7faec0`: live output, persistent function
widgets and steppable numerical jobs first, then D4 BVPs/continuation and the
remaining measured numerical improvements. Its N1–N10 labels are new delivery
packets; the D4–D10 capability contracts above remain open until their own gates
pass. [Canvas/runtime design](live-calculation-canvas-design.md) and
[research decisions/credits](physics-next-round-literature.md) are proposals,
not implementations. This priority update supersedes the older “next is D4”
scheduling sentence without marking D4 complete.


## D4a delivery — 27 October 2026

[N4a/D4a machine collocation](physics-n4a-collocation.md) is implemented with
unknown parameters, optional Jacobians, owned dense output, residual checks and
work/storage limits. Normalized modes, boundary layers and Bratu solutions from
separate guesses pass bounded tests. This supersedes the earlier scheduling
notes: D4b pseudo-arclength continuation is next; fold tracking, automatic branch
identity and MP collocation are not delivered by D4a.


## D4b delivery — 28 October 2026

[N4b/D4b](physics-n4b-continuation.md) follows a real one-parameter BVP family
through the Bratu fold with secant prediction, residual-checked collocation,
independent arclength checks and bounded step retries/storage. This supersedes
the preceding “D4b is next” note. Trace IDs and sampled turning intervals are
explicitly numerical bookkeeping, not proofs of uniqueness or certified folds.
MP collocation and branch switching remain open. The next N-series numerical
packet is N5 MP throughput; D5/D6 quadrature remains mapped to N7.
