# Derivative preparation: literature review and next experiments

**Implemented follow-up:** [native Hessian preparation](physics-hessian-preparation.md) reuses dependency-selected reverse-gradient rows and shared graph inspection. The measurements and review status below describe their original commits.

Reviewed 27 October 2026 against commit `5085cf4`. This is a source/code review,
not a new algorithm implementation or benchmark campaign. Recent references below
include September–October 2026 preprints; their results have not been reproduced
in WolfSymb. Older reports retain their original measurements.

## Current implementation and the immediate gap

The [vector-program report](physics-vector-programs.md) records warm dense solves
of 5.78 ms at 300 variables and 9.31 ms at 400, but first calls still take 3.77 s
and 8.90 s. Those cold totals include several kinds of preparation; they do not
prove that all remaining time is differentiation. Split profiling is the first
experiment, not another cache-size increase.

Code inspection reveals an existing reuse opportunity:

| Component | Current behaviour | Consequence |
|---|---|---|
| `cpp/expr/ops.cpp`, `gradient` | One reverse traversal with dependency filtering and accumulated symbolic adjoints | Reverse-mode symbolic differentiation already exists; introducing it is not new work |
| Same file, `hessian` | Differentiates each gradient row using `gradient`, computes the upper triangle and mirrors it | There is already a batched, symmetry-aware exact route to compare |
| `python/wolfsymb/numerics/optimize.py`, `_derivatives` | Finds variables in each gradient expression, then calls `api.diff` once per dependent entry | Sparse entries are skipped, but dense rows still repeat scalar traversals |
| `python/wolfsymb/numerics/functions.py` | Shares evaluation nodes across vector outputs after derivatives exist | This fixes repeated numerical compilation, not symbolic derivative construction |

Compare the existing native Hessian with dependency-selected reverse-gradient
rows before building a second differentiation engine. Keep compact sparse layouts:
calling the public dense Hessian indiscriminately would undo their storage benefit.
This recommendation follows repository inspection; no speedup is claimed yet.

## Recent primary sources and their relevance

| Source | Method/evidence reviewed | Proposed use and limit |
|---|---|---|
| Hill and Dalle, **asdex**, arXiv:2610.12336v2, 9 October 2026 | JAX sparse differentiation separates structural detection, coloring, compressed differentiation and recovery | Architectural reference for a prepared derivative plan. Its JAX runtime is not a replacement for our exact/MP/Arb contracts. [Paper](https://arxiv.org/html/2610.12336v2) |
| Montoison, Dalle and Gebremedhin, **Revisiting Sparse Matrix Coloring and Bicoloring**, arXiv:2505.07308 | Star/acyclic formulations and neutral-color postprocessing; bicoloring targets Jacobians with dense rows and columns | Consider symmetric recovery for sparse Hessians; bidirectional recovery later for constraint Jacobians. It offers no general compression win for an entirely dense Hessian. [Paper](https://arxiv.org/abs/2505.07308) |
| Hill, Dalle and Montoison, **An Illustrated Guide to Automatic Sparse Differentiation**, ICLR Blogposts, 28 April 2025 | Author-written tutorial connects reusable pattern/coloring preparation with compressed Jacobian/Hessian evaluation | Useful implementation decomposition and cost model. A tutorial and modern software workflow, not the invention of graph coloring or AD. [Article](https://iclr-blogposts.github.io/2025/blog/sparse-autodiff/) |
| Thiede, Burger and Aspuru-Guzik, **Colour me shocked**, arXiv:2609.24720v1, 21 September 2026 | Exact sparse Hessian recovery for local interatomic potentials using coloring and Hessian-vector products | Physics motivation for lattice/local-action Hessians. Linear scaling assumes fixed interaction range/depth and bounded local density; do not extend it to arbitrary dense potentials. [Methods §3.3](https://arxiv.org/html/2609.24720v1) |
| Langer, Hill and Ceriotti, **Truncated automatic sparse differentiation for machine learning interatomic potentials**, arXiv:2609.20510v1, 17 September 2026 | Exact ASD has modest gains on their relatively dense models; larger gains require dropping nonzero couplings | Useful counterexample to universal sparse speedups. Truncation can alter soft modes and is unsuitable as a silent default for our stability reports. [Methods/results](https://arxiv.org/html/2609.20510v1) |
| Mu, Michel, Moses, Kamil, Tatlock, Jacobson and Ragan-Kelley, **Sparse Differentiation in Computer Graphics**, LAFI 2024 | Workshop abstract describes dead-index elimination in JAX/Enzyme to avoid irrelevant derivative calculations | Investigate dependency-aware pruning before emitting derivative code. Existing free-symbol filtering is only a simpler related technique, not this implementation. [Author abstract](https://popl24.sigplan.org/details/lafi-2024-papers/17/Sparse-Differentiation-in-Computer-Graphics) |
| Moses and Churavy, **Enzyme**, NeurIPS 2020; subsequent GPU work, SC 2021 | Differentiation of LLVM IR integrates with compiler optimization; the project documents separate GPU work | Longer-term native machine-precision option after profiling. It does not automatically accelerate symbolic construction, mpmath or Arb evaluation. [Project and citation records](https://enzyme.mit.edu/) |

The 2026 molecular papers address different model/system regimes: one establishes
an exact local-sparsity route under explicit scaling assumptions; the other shows
that practical sparsity can be insufficient and distinguishes exact recovery from
truncation. Neither supports deleting small Hessian entries in our current API.
Here “exact recovery” means no intentional derivative truncation, not exact real
arithmetic or an interval-certified answer.

The Hessian-vector-product lineage includes Barak A. Pearlmutter,
[Fast Exact Multiplication by the Hessian](https://doi.org/10.1162/neco.1994.6.1.147),
Neural Computation 6(1), 147–160 (1994). Modern sparse recovery adds structural
compression around such products; the product idea itself is not new.

## Ordered experiments

These are proposed repository adaptations, not implementations attributed to the
papers and not new runtime guarantees.

1. **Measure and reuse native derivative work.** Profile gradient generation,
   second derivatives, free-symbol/graph traversal, constant conversion, lowering
   and compilation separately. Compare current scalar-entry differentiation,
   native `hessian`, and reverse-gradient rows restricted to dependencies. For
   smooth scalar objectives, test upper-triangle construction with independently
   verified symmetry; preserve explicit fallback for unsupported expressions.
2. **Recognize exact quadratic structure before expansion.** Prototype a bounded
   degree-at-most-two DAG analysis and coefficient assembly. Treat a failed degree
   proof as fallback, not an approximate quadratic. The current dense fixture is
   diagonal plus a rank-one coupling; add genuinely dense, non-low-rank rational
   quadratics so this specialization cannot masquerade as a general solution.
3. **Build reusable derivative plans for nonlinear expressions.** Keep a shared
   primal graph and local first/second derivative rules; compare symbolic row
   propagation with numerical forward-over-reverse Hessian-vector products. A
   numerical derivative plan must retain the chosen precision and supported branch
   semantics; it cannot replace the public exact `diff` result. Avoid full dense
   second-order data at every intermediate node. Prototype bounded vector chunks
   as a separate remedy for the current evaluator-generation limits.
4. **Add sparse compression only where it pays.** Derive a conservative structural
   pattern, prepare a valid coloring, evaluate compressed products and recover all
   structural entries. Measure detection, coloring, products and decompression
   separately. Compare direct star recovery with acyclic/substitution recovery.
   Bicoloring is a later candidate for rectangular residual/constraint systems,
   not the first fix for the dense quadratic benchmark.
5. **Consider compiler/GPU paths after those results.** Test end-to-end batches,
   including compilation, transfers and output conversion, before adding an
   optional backend. No new WolfNum availability or GPU performance claim follows
   from this review. Preserve CPU and arbitrary-precision fallbacks.

A fully materialized dense Hessian already has quadratically many entries. Sparse
coloring cannot remove that output cost. For larger nonquadratic solves, HVP-based
trust-region methods may avoid forming the matrix during iterations, but the
current final report still promises every tangent eigenvalue. Retain full final
validation, or design a separately named and explicitly partial report; a few
Ritz values cannot silently establish positive definiteness.

## Acceptance evidence before implementation claims

Use separate cold/warm timings and the same frozen native build. Test diagonal,
tridiagonal, permuted sparse, block-coupled, diagonal-plus-low-rank and genuinely
dense objectives. Start at 20/100/300/400 variables, extend structured cases to
1,000 and beyond, and extend dense cases only within a stated resource budget.
Include nonquadratic trigonometric/rational potentials, zero factors, soft/negative
modes, active bounds and nonlinear equality constraints.

Compare exact derivatives where practical and numerical derivatives at independent
nonzero points at 15/50/80 digits. Check zeros that occur at only one point, variable
ordering, native contexts, assumptions, cancellation, eviction and thread isolation.
For constrained problems validate the **Lagrangian** Hessian and retain rank and
weak-inequality qualifications. Record all spectrum/residual checks independently
of timing. Compare fresh Mathematica public solves separately from derivative-only
microbenchmarks; timings from the papers are not WolfSymb speed comparisons.

## Attribution and delivery status

Implemented: weighted preparation caches (`89a0eac`), compact Hessian layouts and
banded kernels (`708ef23`), and shared numerical vector programs (`5085cf4`). Native
reverse-gradient/Hessian code predates these follow-ups. None of the newly reviewed
ASD/coloring, dead-index, JAX, Enzyme, truncated-Hessian or GPU methods was added in
this documentation update. Existing library/source credits remain in
[numerical-method credits](numerical-methods-credits.md#derivative-literature-review-27-october-2026).
