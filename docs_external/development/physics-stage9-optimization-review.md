# Stage 9 optimization review — 27 October 2026

**Implemented follow-up (27 October 2026):** priority 1 is now delivered with thread-local weighted caches and derivative-bundle reuse. See [fresh benchmarks and contracts](physics-preparation-cache.md). The prototype tables below remain historical, not current production measurements.

**Later delivery:** priority 2 is partly implemented in [structured Hessians](physics-structured-hessian.md), followed by [shared vector programs](physics-vector-programs.md). General sparse factorization, cross-call factor reuse and Krylov methods from this review remain proposals. The [dated literature update](physics-derivative-literature-2026-10-27.md) now prioritizes reuse of existing native differentiation before new backends.

Stage 9 is implemented in `f94b7c4`; its merged-tree validation is documented in
`59c2f14`. This review identifies further work. **The prototypes below are not
production optimizer changes.** Existing admissibility, KKT and stability
contracts must survive any optimization.

## Measured bottlenecks

The [probe driver](../../tests/benchmarks/physics_stage9_optimization_probes.py)
ran against the isolated committed `f94b7c4` tree. The
[raw data](../../tests/benchmarks/physics_stage9_optimization_probes.json) record
Python/backend versions, all samples, profiles and the native extension SHA-256
`4a9573f87734ed4073d5e3b60ebfe43a090da5bd58b17b02ed23d37b88dc0526`.
Seven warm public-call samples are used per configuration. Every call retains
current feasibility, stationarity and curvature validation, with an additional
check against the known minimum. First-call measurements clear the symbolic
derivative cache and include any lazy backend imports; the first case therefore
includes SciPy startup and should not be compared directly with later first calls.
The machine was not reserved exclusively for these measurements.

There are two distinct setup costs:

1. `_Problem` reconstructs `_Prepared` evaluators on every public solve, including
   each multistart. Symbolic derivatives are cached, but lowered numeric programs
   and converted constants are rebuilt.
2. `NumericFunction._eval_expr` clears its **entire** program dictionary at 64
   entries. A gradient with 100 or 300 distinct outputs cannot retain a complete
   pass. The unchanged warm public calls compiled 201 and 601 programs,
   respectively: objective plus both gradient evaluations. Reusing the evaluator
   alone cannot fix this within-call cache thrashing.

The experimental combined route reuses machine `_Prepared` objects in a bounded
32-entry cache, changes the per-function clearing threshold to at least twice the
output count, and converts exact rational constants directly. It is applied only
inside a restoring context manager in the standalone probe process. It is
single-threaded, and evaluator reuse is machine-only. It is a feasibility probe,
not the proposed production cache design. Changed objectives and starting points
are also checked, so this is not a solved-answer cache.

| Case | Baseline ms | Reuse only ms | Larger output cache only ms | Combined ms | Baseline / combined |
|---|---:|---:|---:|---:|---:|
| Diagonal quadratic, 20 variables | 1.438 | 0.203 | 1.476 | 0.205 | 7.0 |
| Diagonal quadratic, 100 variables | 14.727 | 9.516 | 10.888 | 1.761 | 8.4 |
| Diagonal quadratic, 300 variables | 78.548 | 47.897 | 61.237 | 11.865 | 6.6 |
| Coupled chain quadratic, 100 variables | 23.306 | 15.540 | 16.096 | 1.850 | 12.6 |
| Shifted scalar quadratic, 70 digits | 0.342 | 0.335 | 0.343 | 0.319 | 1.1 |

The combined warm machine profiles compiled zero new programs. Direct rational
conversion alone made relatively small improvements; it is not the main cause.
The scalar MP result is too small a gain to justify a performance claim given
ordinary timing variation. All candidates pass the existing checks and agree
with the exact known minima; the MP shift is checked to absolute error below
1e-55. The chain potential is
`sum((i+1)*(x_i-1)^2) + sum((x_i-x_(i+1))^2)`.

These are within-WolfSymb experiments. **No fresh Mathematica comparisons were
run**, and the older Mathematica times must not be combined with this run to
claim new wins. The production Stage 9 table remains unchanged.

## Recommended order and acceptance gates

### 1. Reusable prepared problems and correctly bounded program caches

Introduce an explicit prepared local-problem object, or equivalent per-call
preparation reused across multistart starts. Separate immutable compiled programs
from mutable iteration data. Fix the 64-entry full-clear policy so one output
vector does not evict itself. Use a memory/node budget, not just an arbitrarily
large entry count. Key reuse by expressions, variable ordering, native context,
working precision, backend and relevant branch/domain assumptions. MP context
identity currently enters the lowering key and requires separate treatment.

Acceptance: cover 63/64/65/100/300 outputs; repeated starts, changed parameters,
variable ordering, expression contexts, thread isolation, cancellation, eviction,
15/50/70 digits and branch-sensitive expressions. Re-run the full Stage 9 cases,
including nonlinear constraints and weak/zero-mode classifications. Record cold,
first solve, repeated solve, memory and fresh matched Mathematica timings. The
prototype results justify implementing this first.

### 2. Preserve Hessian structure and avoid unnecessary dense operations

The 300-variable diagonal problem stores 90,000 Hessian entries for only 300
nonzeros. The 100-variable chain stores 10,000 entries for 298 nonzeros. `_stability`
also forms an identity tangent basis without active constraints and computes
`Z.T @ H @ Z`; in that case the projected matrix is simply H. Box-only active
constraints can select the free coordinates directly.

Start with verified diagonal and banded/sparse quadratic representations.
Dispatch to diagonal division or banded/sparse factorization only after checking
structure and definiteness. Reuse a factorization when the Hessian and scaling
are unchanged. Preserve all eigenvalues when the API promises them, or introduce
an explicit extremal-spectrum report; a few Ritz values must not silently replace
a complete spectrum or prove positive definiteness. Constraint rank, weak active
inequalities and the **Lagrangian** Hessian remain mandatory.

[CasADi's documentation](https://web.casadi.org/docs/) describes sparse symbolic
matrices, differentiation and generated function code. Its approach supports
investigating shared, multi-output derivative programs rather than separate
Python lowering for every component. This is architectural inspiration, not a
proposal to replace WolfSymb's exact expression engine with CasADi.

Acceptance: diagonal, tridiagonal and genuinely dense cases at 20/100/300/1000
variables; include near-flat modes, indefinite Hessians and active constraints.
Measure sparse preparation separately from solves and validation. A dense fallback
must remain available, with a measured crossover rather than a fixed size guess.

### 3. A scalar quadratic MP path

The 70-digit case remains dominated by setup and generic small-matrix machinery.
The current MP quadratic path computes `cholesky` and then calls
`cholesky_solve`, which takes the matrix again; the first factor is unused.
Test reusing that factor. For one variable and proven exact rational quadratic
coefficients, compute the candidate directly and retain independent domain,
stationarity and curvature checks. Avoid building a generic matrix/eigensolver
for a one-by-one problem. Do not generalize this shortcut to transcendental or
ill-conditioned parameter-dependent objectives without explicit guards.

Acceptance: exact shifts from 1e-10 through 1e-100; 30/70/150 digits; cancellation,
negative/zero curvature, infeasible bounds and boundary minima. Check residuals
at higher precision and rerun matched Mathematica timings. No measured speedup
for this proposed specialization is claimed yet.

### 4. Hessian-vector products for larger nonquadratic potentials

After preparation costs are controlled, investigate a trust-region Krylov route
that computes H*v without materializing the full Hessian. Lenders, Kirches and
Potschka's [trlib paper](https://arxiv.org/abs/1611.04718) describes a vector-free
GLTR implementation. [SciPy's optimization tutorial](https://docs.scipy.org/doc/scipy/tutorial/optimize.html)
exposes trust-krylov with Hessian-vector products for large unconstrained problems.
This is an appropriate candidate for coupled-field potentials or discretized
variational problems. It is not a direct replacement for the constrained SLSQP
subset, and cheap iterations do not remove the final stability-validation cost.

Acceptance: compare explicit Hessians and products on matched smooth nonquadratic
problems with identical stationarity targets, iteration/evaluation budgets and
negative-curvature checks. Quantify the extra work needed for a trustworthy
stability report. Retain the current constrained method until a constrained
alternative has its own acceptance evidence.

### 5. Repeated convex quadratic subproblems

For parameter scans with proven convex quadratic objectives and affine
constraints, [Stellato et al., OSQP](https://stanford.edu/~boyd/papers/osqp.html)
support factorization reuse and warm starts. The
[OSQP interface](https://osqp.org/docs/interfaces/python.html) permits numeric
updates with unchanged sparsity. Benchmark this only for sufficiently large or
repeated constrained QPs; a new dependency may cost more than it saves for tiny
unconstrained quadratics. Independently check primal/dual residuals and preserve
local/global certification labels rather than inheriting backend status blindly.

GPU acceleration is a later option for batches of large machine-precision numeric
work. It cannot remove the measured Python compilation/cache problems. The active
Python environment does not expose an importable `wolfnum` module; no claim is
made about installations elsewhere. No GPU measurements or availability claim
for a suitable backend have been made. Require end-to-end timing including
preparation and transfers before choosing a GPU path.

## Reproduction

Run in a separate process; the context manager temporarily swaps internal
functions and restores them, and is not designed for concurrent application use:

```sh
python tests/benchmarks/physics_stage9_optimization_probes.py --output /tmp/stage9-probes.json
```

The committed JSON was generated from the isolated Stage 9 tree. No original
notebook or external downloaded implementation was executed. Credits describe
methods studied, not new implemented backends. The first implementation follow-up
should be prepared-problem reuse and the output-cache fix.
