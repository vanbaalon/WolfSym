# Physics Stage 9 — admissibility and local potential optimization

Implemented 2026-10-27 within the subset below. See the
[public guide](../reference/guide-constraints-optimization.md),
[credits](numerical-methods-credits.md), [tests](../../tests/unit/test_constraints_optimize.py),
and [authored benchmark notebook](../../tests/benchmarks/physics_stage9.wb).

## Delivered scope and evidence

`reduce_real` constructs exact sign charts for univariate rational-polynomial
Boolean constraints over Q. It reuses FLINT QQbar root isolation and comparison;
endpoints remain exact algebraic root objects. Repeated roots, isolated points,
strict endpoints, negation, disjoint intervals and rational poles are covered.
Every retained denominator must be defined throughout the predicate, including
Boolean branches. The converter preserves cancelled source poles; an already
simplified Python DAG needs explicit `excluded` predicates. General CAD,
algebraic/transcendental coefficients and symbolic parameter case splitting are
unsupported. Parameters may be assigned explicit rational values.

`find_instance` uses those sets for one real variable, or a streaming finite
integer enumeration with exact substitution. Positive common-denominator
normalization turns rational polynomial evaluation into integer arithmetic.
`found`, `exhausted`, `candidate_limit` and `time_limit` are distinct. Exhaustion
only applies inside the declared bounds. Time limits cover enumeration, not
symbolic compilation; exact root isolation instead has degree/atom guards.
Cooperative abort is checked in both paths. Huge integer ranges are not pooled
in memory before the candidate budget check.

`find_minimum` uses analytic gradients/Hessians and SciPy SLSQP at machine
precision. Positive-definite quadratic objectives with affine equalities use a
checked Cholesky solve when the candidate lies in bounds. SLSQP can stop on a
small objective change with an inadequate gradient; up to three interior Newton
refinements remain inside the original iteration budget. Variable/constraint
scaling is explicit and configurable. Repeated derivative expressions and
constants are evaluated once per batch; symbolic derivatives have a bounded
128-entry cache. There is no solved-answer cache.

At 16–200 digits, unconstrained and box-constrained objectives use projected,
damped Newton with descent fallback and at most 60 backtracks per iteration.
General nonlinear constraints at multiple precision are explicitly unsupported.
Starting guesses may be machine values; high-precision bounds and scales need
exact data. This path resolves the shift `1+10^-30` at 70 digits and distinguishes
an unresolved machine curvature `2*10^-30` from resolved positive curvature at
80 digits. Neither working precision nor stopping success is an error bound.

`classify_extremum` independently reports scaled KKT stationarity, physical and
scaled constraint violation, active constraints, numerical rank, multipliers and
tangent eigenvalues. It uses the **Lagrangian** Hessian, including nonlinear
constraint curvature. Under independent active normals and strict
complementarity, the nullspace gives the feasible tangent directions. Weakly
active inequalities remain `unresolved_critical_cone`: setting every active
normal to zero could hide feasible unstable directions. Rank deficiency and
near-zero modes are also unresolved. `converged` means feasibility/stationarity
pass without detected negative tangent curvature; inspect the classification
before claiming a local minimum. All stability classifications are numerical,
not certified.

`multistart_minimum` requires a finite domain, seed and start count. Starts use
exact dyadic fractions from a private reproducible PRNG. Every local result is
retained; `best` is the lowest converged candidate, possibly with unresolved
stability. No global bound or global certificate is claimed. NMinimize remains
explicitly unsupported; users can request labeled multistart candidates.

Converted Reduce and FindInstance require explicit Reals/Integers; their default
complex-domain semantics are not silently changed. Integer FindInstance infers
only simple conjunctive finite bounds. FindMinimum supports separate starting
specifications, closed constraints, WorkingPrecision, AccuracyGoal and
MaxIterations. AccuracyGoal is a scaled absolute KKT tolerance, not a claim of
identical Wolfram stopping rules. Unsupported options and high-precision literal
promotion fail. Plain converted FindMinimum requires strict_local_minimum;
unresolved candidates require the Python report rather than losing their diagnostics. Runtime help, public reference examples and VS Code names are
updated.

## Reconstructed physics cases

[Read-only source evidence](../../tests/benchmarks/physics_stage9_source_evidence.json)
retains source hashes, selected cells and notebook-conversion warnings. No
original notebook was executed. These are deliberately small reductions, not
reproductions of the full papers' searches or physical claims.

**Vacuum admissibility.** David Andriot and Fabian Ruehle,
[On classical de Sitter solutions and parametric control](https://arxiv.org/abs/2403.07065),
`MSSS_classicality_check_-_sol_14.nb`, SHA-256
`cd156a6938b4fadcc46736eb3c9c0c9bcce968d831727164ff25b34a3fb63b9b`.
Cell 56 supplies the residual channels
`(T10[1]-6*gs*Ns1*LL^2/(r3*r4*r5*r6))^2` and
`(F1[5]-gs*N51*LL/r5)^2`, with `0<gs<=1` and `LL>0` among its constraints.
Our authored slice fixes all radii and Ns1=N51 to one, T10[1]=3 and F1[5]=1/2.
Thus `S=(3-6*g*L^2)^2+(1/2-g*L)^2`, with exact admissibility `0<g<=1`.
The numerical search uses the closed subdomain `1/10<=g<=1`,
`1/10<=L<=3`, starting at `(2/5,6/5)`; its isolated minimum is `(1/2,1)`.
The excluded open boundaries are not replaced by a claim about all positive L.
Residual, KKT stationarity and feasibility are tested separately at 15/50 digits.
This residual fit does not establish stability of a supergravity potential.

**Bounded tadpole family.** Shi Chen, Damian van de Heisteeg and Cumrun Vafa,
[Symmetries and M-theory-like Vacua in Four Dimensions](https://arxiv.org/abs/2503.16599),
`dS1_9vfinal.nb`, SHA-256
`06834aeaf657c4b778cfc861961a41b3b68cf421cf5652b4264ce026f2346298`.
Cell 21 defines the intersection pairing, cell 65 gives `F.intmat.H`, and cell 88
provides a quantized flux example with saved tadpole 27. For the paired basis
chi=(1,1,1,1,1,1,2,2,2) and its conjugate, let omega=(-1+i sqrt(3))/2:

- J12=`3^10*(1-omega^2)^6*(1-omega)^3`, with J21 swapping the two exponents;
- F=`(-1/1458-i/(486*sqrt(3)), -1/1458+i/(486*sqrt(3)))`;
- H=`(1/729,1/729)`.

Independent exact reduction gives F.J.H=27 in both systems. Scaling this single
pair by integers m,n gives 27mn. Exhausting [-20,20]^2 finds exactly (-1,-1) and
(1,1) for target 27. Target 12 has no witness in this restricted family; it does
**not** exclude target 12 in the full flux lattice searched in source cell 97.
The source is pinned by hash; the paper's later v3 revised the tadpole discussion,
so the saved example is not asserted to obey the latest physical bound.

## Matched performance

Drivers: [Python](../../tests/benchmarks/physics_stage9.py),
[Wolfram Language](../../tests/benchmarks/physics_stage9.wl).
Raw [WolfSymb data](../../tests/benchmarks/physics_stage9_results.json) and
[Mathematica data](../../tests/benchmarks/physics_stage9_mathematica.json)
include all seven timing samples per case, versions and validation evidence.
Existing Wolfbook kernel, Mathematica 15.0.1, ARM macOS. Medians of warm public
calls include Python setup and independent KKT/curvature checks; Mathematica
checks run outside its timer. No GPU path is used. Cached symbolic derivatives
are warm; cold import/compilation costs and memory scaling are not measured.

| Case | WolfSymb ms | Mathematica ms | Mathematica / WolfSymb |
|---|---:|---:|---:|
| Rational sign chart, degree 6 | 0.414 | 0.899 | 2.17 |
| Quintic/pole sign chart | 0.243 | 0.538 | 2.21 |
| Bounded integer family, 1681 checks | 0.893 | 1.411 | 1.58 |
| Positive quadratic, 20 variables | 1.501 | 0.262 | 0.17 |
| Boundary minimum | 0.409 | 0.905 | 2.21 |
| Equality-constrained minimum | 0.284 | 0.430 | 1.52 |
| Vacuum residual, 15 digits | 0.889 | 4.554 | 5.12 |
| Vacuum residual, 50 digits | 2.504 | 4.228 | 1.69 |
| Shifted quadratic, 70 digits | 0.350 | 0.088 | 0.25 |

All nine independent Mathematica acceptance checks pass; seven measured calls
are faster here. The integer loop improved from an exploratory 5.2 ms to about
0.9 ms by removing per-candidate Fraction arithmetic. Quadratic specialization,
derivative caching and constant/duplicate elimination reduced the 20-variable
case, but it remains slower. Profiling identifies Python preparation, per-output
DAG lowering and numerical conversion as remaining overhead. Tiny high-precision
quadratics also remain slower. These are retained gaps, not a universal speed
claim. Larger sparse Hessians and compiled vector derivative evaluation are
future performance work.

Mathematica's initial boundary run met its requested goal but missed our tighter
1e-10 objective check. The retained run requests 12-digit goals and checks the
common 1e-8 acceptance criterion explicitly; WolfSymb returns the boundary to
machine accuracy. Tolerance settings and full outputs are in the driver/data.

## Validation and limitations

The focused suite has 13 passing tests, covering Boolean sign charts, repeated
and irrational roots, nested rational domains, exact witness substitution,
streaming huge bounds, exhaustion versus work/time budgets, local binding,
strict-domain rejection, nonlinear tangent curvature, weak constraints,
precision refinement, deterministic multistart and both physics slices.
The broader selected run has 205 passing tests and the same pre-existing audit
failure: six stale expectations (audit 12–16 and 19) still expect now-supported
Stage 4/5 calls to be rejected. New documentation examples execute during
reference generation. The final selected gate passes 214 tests, excluding the
known stale audit and missing stieltjes_gamma help record. The all-reference
runner segfaults on the frozen native extension, reproduced on the unchanged
Stage 8 checkout with the same warnings; the eleven new reference pages and all
their examples generate successfully. No native code or downloaded source is changed.

Stage 9 is committed as `f94b7c4`, on top of the concurrent core commit
`0b79da3`. The merged committed tree passes 176 selected constraint, quadrature,
compatibility, algebraic and assumption tests with the current native extension.
The shared workspace additionally passes 80 constraint/quadrature/compatibility
checks. Concurrent staged and unstaged changes were preserved. The timing table
above records the original Stage 9 benchmark environment; it is not a fresh
measurement of every subsequent native/core change.


```sh
python -m pytest -q tests/unit/test_constraints_optimize.py
python tests/benchmarks/physics_stage9.py
```

No general CAD, unbounded integer search, certified global optimization,
arbitrary nonlinear MP constraints or critical-cone copositivity solver is
claimed. Non-polynomial objective singularities and nonsmooth points can still
cause local evaluation failure; a local algorithm does not establish global
regularity or global feasibility.

## Further optimization review

The [post-Stage-9 review](physics-stage9-optimization-review.md) identifies the
64-program cache-thrashing threshold and measures prepared-evaluator reuse on
20/100/300-variable quadratics. Its prototypes retain existing validation but
are not production changes or fresh Mathematica comparisons. The review ranks
cache/preparation reuse, structured Hessians and scalar MP specialization, with
acceptance gates and primary-source credits.
