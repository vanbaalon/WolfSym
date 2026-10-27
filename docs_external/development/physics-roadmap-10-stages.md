# Ten-stage plan: practical theoretical-physics calculations

27 October 2026: round-two R1/R2 and [R3a polynomial events](physics-r3-events.md) are implemented. The [next ten delivery stages](physics-numerics-round2-plan.md#next-ten-delivery-stages-after-r3a) start with the R3b MP stiff-method study and production solver, then sensitivities, BVPs, integration, spectra, performance, optimization and discrete physics.

**Next numerical round (27 October 2026):** [body-based gap review and R1–R10 plan](physics-numerics-round2-plan.md), with 100 hash-verified notebooks, 137 reviewed code cells across 33 numerical-workflow notebooks, 13 authored API probes, and a [primary-source algorithm/package and credit ledger](physics-numerics-round2-literature.md). The source evidence is historical; current statuses and remaining work are reconciled in the revised execution plan. R1/R2 are delivered within their documented scope; R3b and R4–R10 remain planned.

**Native machine-arithmetic follow-up:** [bounded scalar instruction evaluation](physics-machine-program.md) reduces general dense 100/200-variable cold calls by 31–32% in an alternating audit. Fresh Mathematica comparisons and ordered-arithmetic fallback tests are recorded; shared dense first-use costs remain open.

**Bounded graph-inspection follow-up:** [reuse of large validated DAGs](physics-numeric-inspection.md) reduces general dense cold calls by about 10–11% in a balanced audit, with explicit metadata budgets. A slower summation compiler experiment was rejected; dense first-use parity with Mathematica remains open.

**First-call preparation follow-up:** [implicit dense layout construction and reduced DAG traversal](physics-preparation-traversal.md) reduce the shared dense first-call cost by 22–26% at 300–600 variables. General dense gains are smaller; the nonlinear control and dense first calls remain behind Mathematica.

**Dense affine gradient follow-up:** [exact affine preparation and compact dense storage](physics-affine-gradient.md) remove the 600-variable cache cliff, with first/warm Mathematica comparisons and full curvature checks. Dense first-use costs remain a priority.

**Native Hessian preparation follow-up:** [dependency-selected reverse rows and shared graph inspection](physics-hessian-preparation.md) implement the first literature-review experiment, with first-call and warm Mathematica comparisons.

**Literature and next experiments (27 October 2026):** [derivative-preparation review](physics-derivative-literature-2026-10-27.md) checks 2024–2026 primary sources and existing native reverse-mode code. Native row reuse is now measured and implemented in the follow-up above; sparse coloring and compiler/GPU methods remain proposals.

**Shared vector-program follow-up:** [joint numerical evaluation](physics-vector-programs.md) removes gradient-program cache churn in the 300/400-variable dense benchmarks, with fresh Mathematica comparisons and bounded scalar fallback.

**Structured Hessian follow-up:** [compact derivative layouts and banded linear algebra](physics-structured-hessian.md) extend the cache work to 1,000-variable diagonal/chain systems, retaining all curvature eigenvalues. Its dense evaluator-cache diagnosis is addressed by the later vector-program follow-up.

**Post-roadmap performance work:** [numerical preparation and cache reuse](physics-preparation-cache.md) implements the first Stage 9 optimization priority, with fresh Mathematica comparisons and explicit remaining slower cases.

Date: 26 October 2026. Status: **Stages 1–10 verified within their documented scope; original-package workflow reproduction gaps remain**.

Source: [notebook gap analysis](notebook-gap-analysis-2026-10-26.md),
[reproducible census and probes](notebook-gap-audit-2026-10-26.json).
The evidence covers 100 downloaded notebooks from 84 papers, with incomplete input extraction.
The objective is reliable, composable calculations in the observed physics workflows, not a claim of
complete Mathematica or third-party package compatibility.

## Delivery order

| Stage | Deliverable | Main dependencies | Size / uncertainty | Physics result unlocked |
|---|---|---|---|---|
| 1 | Faithful conversion and a calculation benchmark suite | Existing converter/runtime | M / medium | Reproduce rule-driven symbolic calculations without silently changing the problem |
| 2 | Assumptions, refinement and domain conditions | 1 | L / high | Simplify physical branches and retain validity conditions |
| 3 | Exact matrix and sparse interfaces | 1–2 | M–L / medium | Coefficient matching, nullspaces, rank and exact mass matrices |
| 4 | Targeted special functions and conditional identities | 1–2 | L / medium | Tail coefficients, shifted-zeta expansions and torus-function ingredients |
| 5 | Shared numerical runtime, roots and interpolation | 1–2; reuse 3–4 | L / high | Precision-aware transcendental roots and reusable numerical functions |
| 6 | Numerical spectra and matrix functions | 3, 5 | L / medium | Dense/generalized spectra and sparse low-lying modes |
| 7 | Coupled numerical ODEs and shooting | 3, 5; 6 for spectral checks | XL / high | RG trajectories, stiff flows and boundary-value mode matching |
| 8 | Composable numerical integration | 4–5, 7 for solution integrands | L / high | Integrated correlators and nested numerical observables |
| 9 | Physical constraints and constrained optimization | 2–3, 5–6 | L / high | Admissible parameter regions, bounded integer witnesses and local vacua |
| 10 | Differential systems and integrated physics validation | 2–9 | XL / high | Resonant local solutions, period transport and checked complete workflows |

Sizes indicate relative engineering scope, not elapsed-time commitments. Stages 7 and 10 require early
feasibility prototypes; do not label an entire stage complete because one easy subcase works. Each stage
is divided below into independently reviewable tickets. Follow the numbered delivery order so the
symbolic improvements remain useful before the larger numerical work is finished.

## Shared contracts and release rules

**Preserve the existing architecture.** The exact expression DAG stays exact. Reuse FLINT/Arb, the
linear solver, scoped contexts, typed errors, budgets, function catalogue, help generation and
hypergeometric/holonomic tools. Numerical approximations belong in explicit numerical objects, not
silently rationalized float literals or fabricated certified balls. Respect the intentional name/binding
semantics in `docs/plan-scoping.md` (internal workspace plan); Mathematica compatibility must not undo them globally.

**Separate four claims.** Track parsing, conversion, successful execution, and mathematical validation
independently. A generic unevaluated function is a valid symbolic object but is not an implementation of
a recognized Mathematica built-in. A successful solver return is not itself evidence of accuracy.

**Use consistent result information.** Numerical result objects share requested/working precision,
input precision, backend, convergence status, domain, diagnostics and error evidence. Preserve existing
trust vocabularies through adapters: exact proof, rigorous enclosure, independent numerical check and
unverified estimate must remain distinguishable. An error estimate is not a rigorous enclosure. Existing
simple APIs can return values; detailed result objects must remain accessible without rerunning a job.

**Finish the public surfaces together.** Every implemented feature needs its Python entry point,
FacetIR/script form, Mathematica conversion and W-wrapper where applicable, help/options, errors,
serialization policy and truthful catalogue coverage. Do not claim differentiation, series, compiled
code or numerical evaluation for a head merely because another backend implements it. Code-generation
support is required only where a stage explicitly names it.

**Verification.** Each ticket has small independent mathematical tests. Each stage also has one or more
named physics fixtures with inputs, domains, expected invariants, precision/tolerance and time/memory
budgets. Use exact identities/residuals first, independent numerical references second, and bounded
Mathematica comparisons when useful. Wolfram evaluations use Wolfbook, read notebook context first and
record kernel/version/inputs; do not execute arbitrary downloaded notebook initialization as a test.
Reconstructed fixtures must say whether they are original inputs, reduced inputs or authored analogues.

**Mathematica performance gate (required for every stage).** Freeze representative physics
workloads before optimizing, and run the same mathematical problem in WolfSymb and a live
Mathematica kernel through Wolfbook. Match exact domains, or requested precision, accuracy and
validation criteria for numerical work. Record software/source/binary versions, hardware, thread
policy, first-call cost, repeated warm timings, setup boundaries and exact residuals or accuracy
checks. Compare complete public operations, including result construction; report conversion/bridge
and reusable-operator setup costs separately when relevant. Publish all cases, wins and losses;
correctness or a speedup against our old version does not establish a win over Mathematica.
Profile slow cases, optimize, rerun correctness and frozen timings, and track remaining deficits
explicitly. Do not mark the performance goal achieved while required cases remain slower.

**Research-informed optimization.** Consult the [2024–2026 linear-algebra
shortlist](linear-algebra-research-2026-10-26.md) for prime specialization, precision-aware
integer products, resident residue buffers and sparse structure reuse. These are
candidate experiments, not compatibility or performance claims. Reproduce the benefit
on our exact/precision-qualified workloads before enabling dispatch.

**Optional WolfNum acceleration.** Probe the installed headers/library/device before using it.
GPU timing includes host packing, uploads, synchronization, downloads and output conversion, with
cold pipeline setup reported separately; resident-only kernel timing is supplemental. Verify actual
GPU placement and output accuracy. Enable GPU dispatch only for demonstrated beneficial workloads.
Exact rational calculations must stay exact: rounded numerical solves are not a substitute without
reconstruction and an exact certificate. Keep a CPU path and document the measured dispatch scope.
The [Stage 3 performance report](physics-stage3-performance.md) is the first recorded comparison;
it has verified wins and explicitly open performance deficits.

**Stage completion.** All required cases below must pass; known unsupported regimes must produce the
documented result/error. Update relevant C++/Python tests, compatibility tests, documentation and
performance records. For numerical work compare at two or more precisions/tolerances and on independent
points; near-zero values need absolute criteria, not only relative error. Exact equality and certified
enclosure are stronger than cross-check agreement and must be reported separately. Freeze performance
budgets after the first runnable prototype; investigate reproducible regressions against that baseline.

**Record progress.** Use ticket states `planned`, `in progress`, `verified`, `blocked`, with an evidence
link and remaining limitation. Stage reports should state which notebook tasks are now possible and
which still depend on unavailable package/data files. Keep this roadmap updated as implementations
change. The acceptance tasks are planned work, not results already obtained.

## Stage 1 — conversion correctness and baseline fixtures

**State: verified (2026-10-26), PW-01.1 through PW-01.5.** See the
[implementation and validation report](physics-stage1-report.md) and
[machine-readable results](physics-stage1-results.json). Verification covers the
defined Stage 1 contracts and reduced physics fixture, not full notebook replay.
The report records a changed installed binary and unrelated help-coverage failures.
Stages 2–3 are verified below; Stages 4–10 remain planned.

**Outcome:** a converted calculation either preserves its mathematical request or explicitly reports
the unsupported part. This stage fixes semantics; it does not promise numerical engines yet.

**Implementation tickets**

- **PW-01.1 — Freeze the evidence.** Rebuild/identify the current extension and record source/binary
  hashes. Turn the 21 audit probes into classified regression fixtures. Recover complete original
  cells for each chosen physics fixture; resolve truncated or approximate evidence before claiming
  notebook compatibility. Keep unavailable package/data dependencies in the fixture manifest.
- **PW-01.2 — Replacements.** Preserve ReplaceRepeated as a distinct operation with iteration budget,
  fixed-point detection and cycle/nonconvergence diagnostics. Preserve RuleDelayed using the existing
  delayed-rule machinery; verify evaluation timing, pattern-variable capture and nested scopes.
- **PW-01.3 — Options.** Replace global option dropping with per-operation option contracts. Separate
  display options from precision, convergence, domain and branch options. Preserve PrincipalValue,
  GenerateConditions, WorkingPrecision, AccuracyGoal and PrecisionGoal in the intermediate form;
  dispatch them only when the target implements them, otherwise issue an explicit unsupported error.
- **PW-01.4 — Unsupported semantics.** Identify recognized System built-ins separately from user-defined
  functions. Report unsupported computation heads, held/evaluation-sensitive constructs and unresolved
  package imports. Preserve inert syntax when useful; never mark it executed. Add a compatibility
  report with source locations and supported/partial/unsupported classifications.
- **PW-01.5 — Baseline runner.** Run authored/reviewed task fixtures in isolated contexts with budgets;
  report parsing, semantics, execution and validation separately. Preserve original archive files.

**Likely code:** `python/wolfsymb/convert.py`, `mathematica.py`, `script.py`, `patterns.py`,
`mathematica_bridge.py`; `tests/unit/test_convert.py`, differential fixtures and the audit tool.

**Required acceptance:** `x //. {x->y,y->z}` reaches z; a replacement cycle terminates with a diagnostic;
delayed RHS evaluation differs correctly from immediate evaluation; the principal-value flag survives
conversion; a 50-digit request is honored or rejected explicitly; arbitrary user functions still work.
A reduced notebook rule-reduction task agrees with the independently checked result.

**Boundary / risk:** do not implement all Hold attributes, dynamic scoping or package loading here.
Unimplemented semantics must be visible. The highest risk is changing intentional native language
behavior while repairing converted Mathematica code; test both entry paths.

## Stage 2 — assumptions, refinement and domain-aware simplification

**State: verified (2026-10-26), PW-02.1 through PW-02.5.** See the
[implementation and validation report](physics-stage2-report.md),
[Stage 2 fixtures](physics-stage2-results.json), and
[updated compatibility audit](physics-stage2-audit-results.json).
Verification covers conservative inference, supported conditional operations and an
authored threshold fixture. General constraint solving and full notebook replay
remain outside this stage; unsupported domains and residual conditions are explicit.

**Outcome:** physical assumptions have consistent scoped meaning across supported operations, including
negative/nonnegative values and real/complex distinctions.

**Implementation tickets**

- **PW-02.1 — Facts and inference.** Audit existing native assumption support before adding a new layer.
  Specify scoped facts for real/complex, integer, positive, negative, nonnegative, nonzero and rational
  intervals. Use three-valued inference: true, false, unknown. Detect inconsistent assumptions without
  deriving arbitrary simplifications from them. Distinguish x>0 from x>=0 at every rule boundary.
- **PW-02.2 — Scoped evaluation.** Apply assumptions before evaluating the body, including nested
  Assuming calls; never leak facts into other expressions, kernels or caches. Include relevant facts
  in cache identity. Map Mathematica assumptions to the native representation with explicit residual
  conditions when the inference engine cannot consume them.
- **PW-02.3 — Refine and ComplexExpand.** Implement conditional square-root, absolute-value, conjugation,
  real/imaginary-part and logarithm rules. Specify ComplexExpand's real-variable default and explicit
  complex variables independently of general default symbol assumptions. Keep branch-changing power
  and logarithm identities guarded.
- **PW-02.4 — Conditional results.** Thread assumptions and retained exclusions through simplification,
  solve and integration entry points. Capture source-domain restrictions before cancellation when a
  compatibility request needs them. Do not redesign every DAG node solely to attach provenance; use
  contextual result metadata and the existing simplify report/domain machinery.
- **PW-02.5 — Search integration.** Give FullSimplify an explicit documented search profile; connect
  conditional transformations without requiring every input to become shorter or fully resolved.

**Likely code:** `api.py`, `script.py`, `domain.py`, `calculus.py`, `solve.py`, `definite.py`,
existing C++ assumption/simplification dispatch and assumption property tests.

**Required acceptance:** sqrt(x²) becomes −x for x<0 and abs(x) for real x; log/product rewrites remain
conditional; x=0 is retained under nonnegative facts; contradictory/nested assumptions behave as
specified; cancellation of (x²−1)/(x−1) retains x!=1 in a condition-bearing workflow. A kinematic or
mass-parameter fixture simplifies on the selected physical domain and is checked on independent points.

**Boundary / risk:** general quantifier elimination belongs to stage 9. Composite-expression inference
starts with supported algebraic forms and intervals, returning unknown elsewhere. Principal branches
and cache leakage are the main correctness risks.

## Stage 3 — exact matrices, sparse arrays and coefficient systems

**State: verified (2026-10-26), PW-03.1 through PW-03.5.** See the
[implementation and validation report](physics-stage3-report.md),
[Stage 3 fixtures](physics-stage3-results.json), and
[updated compatibility audit](physics-stage3-audit-results.json).
Verification covers the exact rational-function coefficient field, bounded sparse
interfaces, an authored IBP-style coefficient solve and an exchange-symmetry
eigenspace. Generic results retain sufficient pivot conditions; numerical spectra
and general parameter-domain stratification remain outside this stage.
Performance is **partially achieved**: the [measured comparison](physics-stage3-performance.md)
has 9/13 lower final medians, nullspace near parity, and three substantial deficits.
The all-cases-faster performance goal remains open.
The [large-matrix follow-up](physics-stage3-scale-performance.md) extends validation to
512×512 dense products, 512×640 rank and 4096×4096 sparse systems (24 comparisons,
246 regression tests). Final timings are qualified by concurrent CPU load; GPU
buffer probes show a promising larger-size crossover but are not an integrated backend.
The [dot/compact-storage follow-up](physics-stage3-dot-performance.md) implements automatic
compact exact matrix results at 256 entries, `normal` materialization, precision-dependent
GEMM, reusable fixed-prime residue planes/CRT and small polynomial solves. It extends
products to 1024×1024, with 31 cross-system checks and 279 regression tests. Targeted
default medians improve on Mathematica in the observed shared-load run; 170-bit fallback
is near parity, and forced Expr-list materialization remains expensive.
The [ordinary-expression follow-up](physics-stage3-normal-performance.md) removes
redundant numeric allocations, adds a compact weak integer index and reuses wrappers
within results. Forced-list 512×512 products drop from 129 to 30 ms in the recorded
runs; explicitly unpacked Mathematica remains faster on small-integer products.
Nine full-result comparisons, 359 selected Python tests and 19 C++ cases pass.

**Outcome:** the existing exact linear engine is usable through the matrix operations that the corpus
actually calls.

**Implementation tickets**

- **PW-03.1 — Matrix contract.** Specify dense/sparse shapes, exact coefficient domains, zero detection,
  duplicate sparse entries, index conventions and conversion between Mathematica's one-based indices
  and native storage. Reject inconsistent dimensions and unbounded automatic densification.
- **PW-03.2 — LinearSolve and reusable factors.** Adapt matrix/vector RHS inputs to existing solve_linear;
  add multiple RHS and reusable factorization when justified. Define singular/inconsistent behavior and
  generic-parameter conditions. Reuse modular/Dixon/interpolation paths rather than copy algorithms.
- **PW-03.3 — NullSpace, MatrixRank and row reduction.** Construct exact nullspace bases from pivot/free
  variables; expose rank with exceptional parameter conditions. Normalize deterministic outputs, while
  validating mathematical equivalence rather than matching Mathematica's basis order.
- **PW-03.4 — CoefficientArrays.** Implement constant/linear extraction first, then sparse degree-d
  coefficient tensors for polynomial inputs with a documented monomial/axis convention. Reconstruct the
  original polynomial as a validation. Handle symbolic coefficients that do not depend on the variables.
- **PW-03.5 — Matrix helpers.** Expose SparseArray construction/Normal, exact integer MatrixPower and
  existing matrix operations consistently. Fix the current eigenvalue diagnostic failure; retain its
  documented exact-degree limitations until stage 6. Add a bounded LatticeReduce adapter using existing
  FLINT infrastructure, returning the transformation when requested.

**Likely code:** `cpp/linear/solve.*`, `bindings/module.cpp`, `script.py`, `solve.py`, `geometry.py`,
`relations.py`; proposed `python/wolfsymb/matrices.py` for the public adapter rather than growing script.py.

**Required acceptance:** exact A X=B; nullspace A N=0 with the correct dimension; rank/nullity agreement;
coefficient-tensor reconstruction; rectangular, singular and sparse cases; parameter specialization that
changes rank; lattice output preserves the lattice. Complete a small IBP-style coefficient solve and
an exact symmetry eigenspace via NullSpace(A−λI), checked by substitution.

**Boundary / risk:** numerical rank is not exact rank; stage 6 specifies its tolerances. General rational
matrix entries require explicit domains. Avoid converting sparse matrices to dense just to use a helper.

## Stage 4 — physics special functions and conditional identities

**Status (2026-10-27): implemented and validated within the bounds below.** Native harmonic/Hurwitz/Barnes/theta heads, generalized Stieltjes coefficients, FunctionExpand integration, Whittaker/polynomial wrappers and all public surfaces are covered by the [Stage 4 report](physics-stage4-report.md). The report records 50/80-digit checks, source-cell physics ingredients, fresh and cached Mathematica timings, and explicit unsupported derivatives/domains.

**Outcome:** the most useful missing scalar functions compute values and participate in the symbolic
operations needed by the selected notebooks.

**Implementation tickets**

- **PW-04.1 — Contracts and heads.** Specify HarmonicNumber[n] and [n,r], HurwitzZeta[s,a], BarnesG[z]
  and EllipticTheta[j,z,q] (including the two-argument constant form). Fix poles, domains, branches,
  Mathematica argument conventions and serialization before wiring evaluators. Verify the installed
  FLINT signatures on every supported build, not just current online documentation.
- **PW-04.2 — Harmonic and shifted zeta.** Exact finite sums for nonnegative integer n; useful integer-r
  reductions and continuation in a documented complex domain. Use polygamma/Hurwitz-zeta relations
  with limits at removable singularities, not subtraction of two poles. Add shifts, argument derivatives
  and the Taylor/Laurent cases used by tail and weak-coupling fixtures.
- **PW-04.3 — Barnes G and theta.** Bind existing Arb routines. Add exact special values, recurrence /
  quasi-period checks and controlled series in the arguments actually needed. Theta's q-versus-τ and
  z normalization are explicit adapter rules; q fractional powers and near-unit-circle regimes need
  branch tests. Unsupported parameter derivatives remain declared derivative objects or typed errors.
- **PW-04.4 — FunctionExpand dispatcher.** Coordinate existing Gamma/polygamma shifts, hypergeometric
  reductions and new harmonic identities. Return conditions when transformations alter the represented
  domain; retain branch/path data. Add WhittakerW via the existing U representation and small
  Chebyshev/Gegenbauer polynomial cases where supported by fixtures, with normalization checks.
- **PW-04.5 — Integration into the system.** Update differentiation, series, numeric evaluation, printing,
  catalogue, bridge and help. For each head publish an operation-by-operation support table. Reuse
  existing parameter-derivative and epsilon-expansion machinery rather than introduce a competing path.

**Likely code:** `cpp/expr`, `cpp/numeric/eval.*`, `cpp/series`, derivative dispatch, `catalogue.py`,
`api.py`, `hypergeom/special.py`, `hypergeom/transform.py`, `summation.py` and converter/bridge tables.

**Required acceptance:** H₅=137/60; HurwitzZeta(2,3)=π²/6−5/4; BarnesG(5)=12; recurrence/shift and theta
quasi-period identities; stable values near the selected singular limits; 50/80-digit cross-checks on
well-conditioned real and complex cases. Reproduce one gravitational-tail coefficient, one shifted-zeta
coefficient and one Barnes/theta ingredient with original parameter conventions recorded.

**Boundary / risk:** no general Heun/MeijerG engine or entire orthogonal-function library. Barnes G is
entire but logarithmic representations introduce branch choices; test the function and its logarithm
separately. Avoid making expensive numerical work part of automatic exact construction.

## Stage 5 — numerical contracts, nonlinear roots and interpolation

**Status (2026-10-27): numerical implementation and acceptance verified.** See the [Stage 5 report](physics-stage5-report.md): explicit approximate values, NumericFunction adapters, local real/complex/system roots, linear/Hermite interpolation, a corpus horizon inversion and a 50-digit stiff implicit step. The isolated regression gate passes 179 tests and 27 Mathematica comparisons. Packaging-extra integration and pre-existing exact-only import issues are handed to the packaging/core owners. Performance is partially achieved; the report retains the slower bracket/interpolation cases.

**Acceleration follow-up (2026-10-27):** implemented native batched interpolation, ITP brackets, fused Taylor Newton/Halley, verified mixed-precision refinement and sparse Jacobians. See [implementation, primary sources, measured gains and remaining gaps](physics-numerical-acceleration.md). The combined core/numerics gate passes 504 tests (3 existing skips), plus 27 frozen Stage-5 comparisons; new benchmarks include sparse systems through 8192 variables. Each implementation part is committed separately. [Algorithm and software credits](numerical-methods-credits.md) accompany the implementation; each subsequent stage should update its public documentation, benchmark evidence and credits before committing.

**Outcome:** one reusable numerical foundation for stages 6–9, including usable function objects and
honest precision/error behavior.

**Implementation tickets**

- **PW-05.1 — Numeric values and options.** Define explicit approximate real/complex scalars and array
  adapters alongside Expr/Ball. Preserve input accuracy; increasing working precision cannot invent
  accurate digits from machine inputs. Specify separate precision, absolute/relative tolerance and
  iteration-budget options. Do not map decimal digits blindly to a single relative tolerance.
- **PW-05.2 — Backend feasibility.** Inventory installed Arb facilities and optional numerical libraries;
  establish a `numerics` extra if needed. Preferred machine backend: established NumPy/SciPy routines;
  preferred certified scalar backend: existing FLINT/Arb. Evaluate a multiple-precision backend for
  roots, dense linear solves and implicit ODE stages. Record tested versions and licensing/build impact.
  Prototype a stiff implicit step at 50 digits now: inability to do it is a stage-7 dependency, not a
  reason to silently fall back to double precision.
- **PW-05.3 — NumericFunction protocol.** Adapt expressions/compiled functions, Python callbacks and
  numerical solution objects to scalar/vector evaluation with domain, precision and shape information.
  Make derivative availability explicit; symbolic/automatic derivatives first, numerical differences
  with declared error limits as a fallback. Callbacks without interval extensions cannot yield certified
  enclosures merely because the outer operation uses Arb.
- **PW-05.4 — FindRoot.** Implement bracketed real scalar roots and safeguarded Newton/trust-region
  methods for systems; support complex variables via a holomorphic Jacobian or real/imaginary splitting.
  Distinguish residual convergence from small steps and detect singular/ill-conditioned Jacobians.
  Expose guesses, brackets, residuals and stopping reasons. It is a local solver, not an all-roots oracle.
- **PW-05.5 — Interpolation.** Provide one-dimensional piecewise interpolation with derivative evaluation,
  vector/complex values, domain checks and explicit extrapolation policy. Cubic Hermite with supplied
  derivatives and an ordinary sampled-data interpolant cover the first workflows. Track interpolation
  error separately from the source data's error; a smooth curve is not evidence of accuracy.

**Likely code:** proposed `python/wolfsymb/numerics/{values,options,functions,roots,interpolation}.py`,
`api.py`, `codegen.py`, `objects.py`, `script.py`, and optional dependencies in `pyproject.toml`.

**Required acceptance:** cos(x)=x from a bracket; a complex root; a coupled system with independently
checked residuals; an ill-conditioned/multiple-root case that does not overclaim accuracy; cubic
reproduction and interpolation derivative checks; precision-preserving callback composition. Solve a
reduced horizon/matching equation drawn from the corpus. A machine-only callback rejects unsupported
50-digit evaluation rather than printing extra digits.

**Boundary / risk:** no global nonlinear-root completeness or arbitrary multidimensional interpolation.
Avoid a second symbolic number system. Optional dependencies must not break exact-only installations.

## Stage 6 — numerical spectra and matrix functions

**Status (2026-10-27): implemented and validated within the boundaries below.** Dense real/complex spectra, homogeneous generalized pencils, sparse partial spectra, defective matrix exponentials and tolerance-dependent rank are available. See the [Stage 6 report](physics-stage6-report.md), [numerical spectra guide](../reference/guide-numeric-spectra.md) and [credits](numerical-methods-credits.md). The selected regression gate passes 516 tests; 26 matched comparisons cover 15/50/80 digits, dense matrices through 512 and sparse matrices through 8192. Sparse shift-invert beats the matched Mathematica reciprocal-pencil baseline on these three sizes; small/dense cases remain slower. Higher-precision generalized/sparse pencils and repeated-spectrum certification are explicitly unsupported.

**Outcome:** numerical mass matrices and mode operators are no longer restricted to exact quadratic
characteristic factors.

**Implementation tickets**

- **PW-06.1 — Dense spectra.** Dispatch real symmetric/complex Hermitian matrices separately from general
  matrices. Implement Eigenvalues/Eigenvectors/Eigensystem with explicit precision and normalization.
  Use established machine routines; use available Arb eigenvalue machinery for appropriate higher-
  precision/enclosure requests, respecting its simple/multiple-spectrum restrictions.
- **PW-06.2 — Generalized eigenproblems.** Support A v=λ B v with the correct general or Hermitian
  definite solver. Preserve homogeneous eigenvalues α/β so singular B and infinite values are explicit.
  Reject unsupported high-precision pencils rather than form an unstable B⁻¹A without justification.
- **PW-06.3 — Sparse partial spectra.** Add iterative selection of a small requested part of the
  spectrum, with shift-invert where the factorization backend supports it. Record convergence per
  eigenpair, iteration budget and residual; return partial convergence explicitly.
- **PW-06.4 — MatrixExp and numerical rank.** Add a stable numerical matrix-exponential route independent
  of exact eigenfactorization, including defective matrices. Specify a scale/tolerance-dependent
  numerical rank distinct from exact MatrixRank. Preserve exact algorithms for exact requests.

**Likely code:** matrices adapter from stage 3; new numerical linear-algebra module; `cpp/numeric`,
FLINT matrix bindings, `script.py` and `convert.py`.

**Required acceptance:** x³−2 companion spectrum; Hermitian degeneracy; defective Jordan-block
exponential; generalized problem with singular B; sparse partial spectrum. Check normalized residuals
such as ||Av−λBv||/((||A||+|λ|||B||)||v||), with a separate homogeneous test for β=0. Compare invariant
subspaces for degeneracy, not arbitrary eigenvector phases. Validate a small magnon spectrum and a
mass-matrix stability example using independent checks and precision refinement.

**Boundary / risk:** small residuals alone do not bound eigenvalue error for nonnormal matrices.
Report conditioning/cluster information where available. Do not promise certified generalized/sparse
eigenvectors before a validating backend exists.

## Stage 7 — coupled ODEs, events and boundary-value shooting

**Status (2026-10-27): implemented and validated within the documented bounds.**
PW-07.1–5 provide machine stiff/nonstiff integration, multiprecision Taylor and
exact finite polynomial lifts, reusable dense solutions, events, converted
NDSolve and single/multiple shooting. The 18 matched IVP comparisons include
50-digit and 256-component workloads. The reduced 20-component RG flow passes
precision refinement and a short-window full-gauge comparison. **Full original
trajectory reproduction remains blocked:** the source's literal stop predicate
is already true at its initial point; it was not silently repaired. See the
[Stage 7 report](physics-stage7-report.md), [ODE guide](../reference/guide-numeric-odes.md)
and [credits](numerical-methods-credits.md).

**Outcome:** an RG or cosmological flow produces a numerical solution object that can be differentiated,
sampled, root-solved and integrated later.

**Implementation tickets**

- **PW-07.1 — Equation lowering.** Translate first-order systems and higher-order ODEs with initial
  conditions to a canonical state system. Validate missing/duplicate conditions, independent variables,
  parameter values and singular initial points. Supply Jacobians and sparsity from symbolic derivatives.
- **PW-07.2 — Adaptive integration.** Provide nonstiff and stiff machine solvers, plus a bounded,
  documented arbitrary-precision route for the selected stiff and nonstiff fixtures. Reuse the stage-5
  prototype and linear solves; determine the production backend from measured residuals/costs. A
  simple explicit solver alone does not complete this ticket.
- **PW-07.3 — Dense output and events.** Wrap solver interpolation in NumericFunction. Implement terminal
  and directional events, localized event times, reverse-time integration, piecewise RHS breakpoints
  and restart semantics. Translate the event subset used by the RG notebook or emit a clear diagnostic.
  Event detection guarantees require stated assumptions; sampled sign changes can miss tangencies.
- **PW-07.4 — NDSolve interface.** Return reusable solutions with actual domain, tolerances, steps,
  termination reason and precision information. Support both the documented Python form and converted
  rule-style substitution for the initial corpus subset. Handle complex nonholomorphic RHS by splitting
  into real variables rather than passing an invalid complex Jacobian to a stiff solver.
- **PW-07.5 — Shooting.** Compose flow evaluation with FindRoot for boundary residuals; support multiple
  shooting for the selected unstable case if single shooting fails its conditioning check. Include
  boundary conditions and solution normalization in the root problem.

**Likely code:** `numerics/ode.py`, `numerics/shooting.py`, stage-5 result/function types,
`calculus.py`, `convert.py`, `script.py`; reuse C++ evaluation/compiled Jacobians.

**Required acceptance:** analytic oscillator and stiff-decay systems; complex system; backward flow;
terminal event and breakpoint; independent residual/dense-output checks. Reconstruct a reduced
20-component RG task with its actual parameter conventions, then run the original selected parameter
set when all inputs are available. Check at increasing precision, including a 50-digit working run
whose accepted output accuracy is explicitly measured. Reproduce a shooting eigenvalue with boundary
residual and normalization checks. Test cleanup/cancellation and reuse of a completed solution.

**Boundary / risk:** no general PDE/FEM or DAE solver in this stage. High-precision stiffness is the
largest backend risk; stage completion requires the nominated stiff precision fixture, not blanket
Mathematica parity. Missing original data cannot be replaced by an authored fixture without labeling it.

## Stage 8 — numerical integration of actual observables

**Status (2026-10-27): implemented and validated within the documented subset.**
Scalar Arb integration, numeric guards, vector/complex callbacks, bounded rational PV,
variable-bound nesting, 2D/3D machine cubature, weighted oscillation and separate
error evidence are available. Curvature g=2 is checked through cutoff 120 and
50 working digits; the leading-block cosmology reduction agrees under two domain
parameterizations. All 17 matched Mathematica comparisons pass accuracy checks;
16 are faster in this run, while the 50-digit callback remains slower. See the
[Stage 8 report](physics-stage8-report.md), [quadrature guide](../reference/guide-numeric-quadrature.md)
and [credits](numerical-methods-credits.md) for precision, truncation, timing and regression limits.

**Outcome:** the existing quadrature works through NIntegrate and can compose with special functions,
callbacks, interpolants and ODE solutions without hiding error sources.

**Implementation tickets**

- **PW-08.1 — Public adapter.** Map supported iterator forms and options to existing integrate_numeric.
  Preserve finite/infinite bounds, explicit interior breakpoints, orientation and requested precision.
  Handle complex contours through a stated parameterization and Jacobian.
- **PW-08.2 — Callable integrands.** Add NumericFunction evaluation, numeric guards and precision
  negotiation. Handle vector/complex output and cache only values whose precision/domain keys match.
  Keep Arb certification only when every integrand and transformation supplies valid enclosures.
- **PW-08.3 — Singularities and principal values.** Reuse endpoint regularization and splitting. Implement
  a bounded principal-value class with a documented symmetric limiting/subtraction prescription;
  distinguish it from an ordinary divergent improper integral. Unsupported pole structures must fail.
- **PW-08.4 — Nested and low-dimensional domains.** Add iterated integration with variable inner bounds
  and explicit inner/outer error budgets; then a selected 2D/3D adaptive backend. Track quadrature,
  interpolation and source-solver errors separately. Nesting certified point samples does not by itself
  certify the outer integral; return an estimate unless the whole construction is enclosed.
- **PW-08.5 — Oscillation and diagnostics.** Support the oscillatory subclass actually needed by fixtures,
  with interval splitting or a suitable established rule. Record evaluations, subintervals, failed
  regions and error evidence. Treat incompatible Method names explicitly rather than ignoring them.

**Likely code:** `integration.py`, `definite.py`, `residues.py`, new `numerics/quadrature.py`,
converter iterator/option handling and numerical function adapters.

**Required acceptance:** ordinary divergence versus PV integral of 1/x on [−1,1]; endpoint singularity;
infinite interval; complex contour orientation; polynomial double integral with variable bounds;
integral of an ODE solution. Validate the Curvature notebook's reduced observable and selected full
parameter point with increasing truncation cutoff and precision. Add a reduced nested conformal-block
integral from the cosmology track and compare an independently parameterized evaluation.

**Boundary / risk:** no universal high-dimensional Monte Carlo engine or arbitrary distribution
integration. High requested digits do not compensate for inaccurate interpolated input or truncation.

## Stage 9 — admissibility constraints and local optimization

**Status (2026-10-27): implemented and validated within the documented subset.**
Exact Q-rational univariate sign charts, real/bounded integer witnesses, scaled
local minimization, reproducible multistart candidates and Lagrangian tangent
stability checks are available. MP optimization supports unconstrained/box
objectives; symbolic parameter case splitting and NMinimize remain unsupported.
Both pinned notebook reductions pass; all nine Mathematica checks pass, with
seven faster measured calls and two retained performance gaps. See the
[Stage 9 report](physics-stage9-report.md),
[public guide](../reference/guide-constraints-optimization.md) and
[credits](numerical-methods-credits.md).

**Performance follow-up before further numerical expansion:** the
[post-Stage-8 literature review](physics-optimization-literature-2026-10-27.md)
prioritizes reusable quadrature rules, exact separability/representation integrals,
native Taylor execution, exponential actions, batched spectral validation and
bounded Levin experiments. It includes new exploratory measurements and explicit
acceptance gates. These are proposed optimizations, not completed roadmap stages.

**Outcome:** users can select physical solutions and minimize constrained potentials within clearly
defined domains, with evidence for what was and was not proved.

**Implementation tickets**

- **PW-09.1 — Real univariate Reduce subset.** Use exact real-root isolation and sign charts for Boolean
  combinations of rational-polynomial equalities/inequalities with numeric exact coefficients. Retain
  excluded denominator roots and open/closed endpoints. Support bounded symbolic-parameter cases only
  when their exceptional loci can be enumerated and verified.
- **PW-09.2 — Feasible witnesses.** Add FindInstance for that real subset and bounded integer polynomial
  constraints using exact checking of candidates. A finite exhaustive search can prove no witness
  within its stated bounds; a stopped heuristic search cannot prove global nonexistence.
- **PW-09.3 — FindMinimum subset.** Add constrained local minimization using symbolic gradients/Hessians
  and a supported established backend. Scale variables/constraints, respect boundaries and expose
  stationarity, constraint violation and stopping information. Include a bounded multiple-precision
  local path for selected cancellation-sensitive cases; record backend limitations.
- **PW-09.4 — Global-search policy.** Expose reproducible multistart as candidate search with explicit
  seed, domain and budget. Do not present it as a proof of a global minimum. NMinimize compatibility is
  supported only for the explicitly implemented method/domain subset, with a global bound/certificate
  where the algorithm actually produces one; otherwise return a labeled candidate or unsupported scope.
- **PW-09.5 — Stability classification.** Connect exact conditions and numerical spectra to potential
  extrema. Use Hessians on feasible tangent directions for constrained minima, not blindly the full
  unconstrained Hessian; retain unresolved zero modes and parameter conditions.

**Likely code:** new `constraints.py` and `numerics/optimize.py`; existing `solve.py`, exact root
isolation, assumption/domain APIs, gradients/Hessians, stage-6 spectra and converter options.

**Required acceptance:** exact disjoint intervals with excluded poles; strict/non-strict endpoints;
bounded integer witness with exact substitution; exhausted bounded search versus timeout distinction;
an interior minimum, boundary minimum and saddle; reproducible multistart. Reconstruct a small vacuum
admissibility case and a bounded tadpole-constraint case, and validate stationarity/feasibility separately.

**Boundary / risk:** full multivariate CAD, unrestricted Diophantine problems and certified global
optimization of general transcendental potentials remain outside this plan. Near-flat physical
directions require precision studies and must not be classified solely by machine eigenvalue signs.

**Post-Stage-9 performance follow-up:** the
[optimization review](physics-stage9-optimization-review.md) prioritizes prepared
problem reuse and the 64-entry evaluator-cache cliff, then structured Hessians
and scalar MP quadratics. It records validated exploratory 20/100/300-variable
measurements, not production optimizations or new Mathematica wins.

## Stage 10 — linear differential systems and complete physics tasks

**Delivered 27 October 2026:** [implementation, validation and performance report](physics-stage10-report.md).
PW-10.1–PW-10.4 cover bounded homogeneous Q(x) systems, canonical logarithmic bases,
certified paths and condition-selected solution objects. PW-10.5 has eight passing
fixtures, including four labeled analogues; original FIRE/supercharge/RG/QNM
reproductions remain blocked or unclaimed. The report separates those statuses.
Period transport beats the tested NDSolve baseline; constant transport still trails
Mathematica MatrixExp. Source provenance, credits and remaining gaps are retained.

**Outcome:** the pieces combine into useful analytic/numerical differential-system workflows and a
measured set of complete physics calculations.

**Implementation tickets**

- **PW-10.1 — Reuse audit and system representation.** Inventory `calculus.frobenius`,
  `hypergeom.system`, `germ`, continuation and `cpp/holonomic` first. Extend or adapt these to rational
  first-order systems Y'=A(x)Y and scalar higher-order equations, with singularities, parameter
  exclusions, basis normalization and initial data. Do not create a parallel holonomic engine.
- **PW-10.2 — Regular-singular bases.** Implement supported ordinary/Fuchsian local bases, including
  repeated exponents, integer resonances, logarithms and non-diagonal residue matrices. Use exact
  recurrences and existing series/tensor-linear tools; verify substitution to the claimed truncation
  order and completeness of the fundamental basis. Expose unsupported irregular singular points.
- **PW-10.3 — Connection and transport.** Reuse path/germ conventions and certified transport where
  applicable; compute connection matrices at overlap points with conditioning checks and precision
  refinement. Record path, sheet, normalization and exceptional divisors. A truncated local series is
  not a global solution, and sharing an ODE is not proof of function equality without initial data.
- **PW-10.4 — Selected DSolve interface.** Expose supported coupled linear systems through a documented
  solution/basis object; map to explicit formulas only where justified. Support initial/boundary
  conditions within the implemented class and keep residual checks. No implied general nonlinear/PDE
  DSolve coverage.
- **PW-10.5 — Physics acceptance campaign.** Run the fixed workflow set below through public APIs,
  including conversion where claimed. Produce runnable examples, timing/memory/precision records and a
  compatibility report that separates native capability from package dependencies. Fix integration
  defects in the owning earlier stage rather than duplicating ad hoc logic in the examples.

**Likely code:** `hypergeom/system.py`, `germ.py`, `continuation.py`, `calculus.py`,
`cpp/holonomic`, public adapters, `examples/physics` and differential/benchmark fixtures.

**Required differential-system acceptance:** ordinary point, a resonant logarithmic system, a Jordan
residue case, a scalar-to-system round trip and a Picard–Fuchs example. Check coefficients exactly,
fundamental-matrix rank, ODE residuals at independent points, connection inversion and a loop with
known monodromy. Degenerate parameter values need separate tests, not a generic-parameter formula.

**Required integrated workflow set**

| Task | Source inspiration | Evidence needed |
|---|---|---|
| Logarithmic gravitational-tail coefficient | 2607.12151 | Exact special-function reduction and independent numerical samples |
| Coefficient matching / small IBP system | 2406.15549 or authored reduced analogue | Exact residual, rank and basis reconstruction; no implied FIRE compatibility |
| Magnon or mass spectrum | 2412.02741 / 2503.16599 | Exact checks where possible, numerical residuals and degeneracy handling |
| Coupled RG flow with stop event | 2507.18304 | Initial conditions, event localization, independent residuals and precision refinement |
| Boundary-value mode matching | 2501.17231 or reduced analogue | Boundary residual, normalization and independent root/spectral check |
| Integrated curvature observable | 2211.03203 | Quadrature and truncation convergence reported separately |
| Vacuum admissibility and constrained extremum | 2403.07065 / 2503.16599 | Domain/constraint satisfaction, stationarity and qualified stability conclusion |
| Resonant period system | 2404.03456 / 2405.04584 | Series recurrence, connection/monodromy and off-grid residual checks |

Every source-specific entry must identify the selected notebook, complete source cell, dependencies,
parameters and any reduction. If inputs are unavailable, mark that source reproduction blocked and
retain the labeled analogue separately; it does not count as a successful original-notebook replay.

**Boundary / risk:** package-level FeynCalc/xAct/FIRE emulation, general Heun functions, irregular/Stokes
classification and broad PDE solving are follow-up projects. This stage succeeds when its nominated
system classes and workflow fixtures are verified; it must publish remaining Mathematica gaps.

## Engineering decisions to settle at the named stage

These are implementation choices with concrete decision points, not permission requests or reasons to
delay independent work.

| Decision | Stage | Evidence / default |
|---|---|---|
| Compatibility strictness for recognized unsupported built-ins | 1 | Explicit unsupported diagnostics by default for execution; inert conversion remains available |
| Scoped fact representation and conditional result envelope | 2 | Extend existing APIs; verify cache isolation and domain preservation first |
| Sparse public representation and index conversion | 3 | Match native objects/serialization; avoid unnecessary densification |
| Theta normalization and special-function branches | 4 | Mathematica convention fixtures plus installed Arb signatures |
| Optional numerical dependencies and high-precision stiff backend | 5 | Prototype and record accuracy/cost before stage 7 relies on them |
| Eigenvalue ordering and degenerate subspace policy | 6 | Document a deterministic compatibility convention; validate subspaces independently |
| Dense-output, event and restart semantics | 7 | Demonstrate composition with roots and quadrature |
| Nested-integral error accounting | 8 | Explicit error sources; certification only for an enclosed whole computation |
| Optimization globality claim | 9 | Local/candidate unless an actual global bound is available |
| Supported rational-system singularity classes | 10 | Existing holonomic coverage plus the nominated resonant fixtures |

## Backend evidence checked while planning

The installed FLINT headers expose `acb_hurwitz_zeta`, `acb_barnes_g`, `acb_modular_theta` and
`acb_mat` eigenvalue routines. This establishes reusable backend availability, not ready-made WolfSymb
API coverage or support for every argument regime. See the primary
[FLINT complex-function documentation](https://flintlib.org/doc/acb.html).

For the proposed optional machine backend, SciPy documents adaptive ODE integration with dense output
and events in [solve_ivp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html).
Its complex stiff methods have differentiability restrictions. These routines do not by themselves
satisfy the arbitrary-precision requirement. SciPy's
[linear-algebra documentation](https://docs.scipy.org/doc/scipy/reference/linalg.html) covers ordinary
and generalized eigensystems; the selected routines and installed versions still need stage-5/6 probes.

## First implementation unit

Start with **PW-01.1–PW-01.3**: freeze the baseline, repair repeated/delayed replacement, and preserve or
explicitly reject calculation-changing options. This provides a trustworthy foundation for every later
claim of notebook compatibility. Do not begin by broadening the function-name table alone.
