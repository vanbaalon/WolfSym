# Numerical methods: credits and provenance

This page records the methods and software used by the Stage-5 and Stage-6 numerical workflows
and the acceleration follow-up (2026-10-27). See the
[acceleration report](physics-numerical-acceleration.md) for implementation scope,
benchmark conditions, gains and remaining losses. Earlier exact-matrix research is
in the [linear-algebra review](linear-algebra-research-2026-10-26.md).

## Algorithms and research

| Source | Contribution used in WolfSymb |
|---|---|
| Fredrik Johansson and the FLINT contributors, [nfloat documentation](https://fredrikj.net/fdoc/html/nfloat/index.html). | Contiguous fixed-precision arithmetic for native interpolation, scalar roots and real matrix residuals. WolfSymb calls FLINT; the arithmetic is not a new WolfSymb implementation. |
| I. F. D. Oliveira and R. H. C. Takahashi (2021), [An Enhancement of the Bisection Method Average Performance Preserving Minmax Optimality](https://doi.org/10.1145/3423597); Paul Northrop's [ITP documentation](https://paulnorthrop.github.io/itp/reference/itp.html). | Native and portable ITP bracketing and parameter choices. WolfSymb adds residual, budget and serialized-output checks. Northrop's R code is not copied or required. |
| Songchen Tan, Keming Miao, Alan Edelman and Christopher Rackauckas (2025), [Scalable higher-order nonlinear solvers via higher-order automatic differentiation](https://arxiv.org/abs/2501.16895). | Inspiration for fused Taylor-mode derivatives and scalar Halley iteration. Halley's method is classical; this implementation is a safeguarded scalar specialization, not the paper's multivariate solver. |
| C. T. Kelley (2023), [Newton's Method in Three Precisions](https://arxiv.org/abs/2307.16051). | Inspiration for lower-precision factors with higher-precision residual refinement. WolfSymb uses single/double or double/multiprecision CPU arithmetic with checked fallback, not the paper's half-precision/GMRES combination. |
| Avik Pal et al. (2024; revised 2025), [NonlinearSolve.jl: High-Performance and Robust Solvers for Systems of Nonlinear Equations in Julia](https://arxiv.org/abs/2403.16341). | Architectural inspiration for Jacobian structure and solver selection. This is not a dependency or code port; sparse coloring, matrix-free Krylov and GPU solving are not implemented here. |
| J. M. Varah (1975), [A lower bound for the smallest singular value of a matrix](https://doi.org/10.1016/0024-3795(75)90112-3). | The strict row-diagonal-dominance inverse-norm bound supplies the condition bound for the tridiagonal specialization. |
| R. P. Brent (1973), *Algorithms for Minimization Without Derivatives*; G. E. Alefeld, F. A. Potra and Yixun Shi (1995), [Algorithm 748: Enclosing Zeros of Continuous Functions](https://doi.org/10.1145/210089.210111). | Machine bracket alternatives and benchmark controls call SciPy's [brentq](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.brentq.html) and [toms748](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.toms748.html). |

Linear and cubic Hermite interpolation, Horner evaluation, Newton iteration,
backtracking and LU factorization are established methods. The work here integrates
them with WolfSymb's expression programs, precision contracts and native loops.

## Software and benchmark acknowledgments

- [FLINT](https://flintlib.org), including Arb/Arf/nfloat, and its contributors;
  [GMP](https://gmplib.org) and [MPFR](https://www.mpfr.org) provide underlying
  arithmetic. Native-library notices are in [NOTICE](../../NOTICE).
- [NumPy](https://numpy.org), [SciPy](https://scipy.org), [mpmath](https://mpmath.org)
  and their contributors supply optional arrays, linear algebra and portable
  multiprecision fallback. SciPy supplies the LAPACK interfaces and SuperLU sparse
  factorization used here; the linked BLAS/LAPACK implementation depends on the installation.
- [nanobind](https://github.com/wjakob/nanobind) supplies Python/C++ bindings.
- Wolfram Research's [Mathematica](https://www.wolfram.com/mathematica/) supplies
  comparison results through Wolfbook on the existing kernel, not a runtime
  dependency. The authored [benchmark notebook](../../tests/benchmarks/physics_acceleration.wb)
  and adjacent drivers/results record methodology and versions.

Research attribution is separate from software licensing: cited papers are not
bundled implementations. No WolfNum or GPU backend was used for these results.
Performance claims apply only to recorded workloads and precision settings.

Future numerical stage commits should update public behavior documentation,
benchmark evidence and relevant credits together, distinguishing implemented
methods from research proposals.

## Stage 6: spectra and matrix functions

- Joris van der Hoeven and Bernard Mourrain (2017),
  [Efficient certification of numeric solutions to eigenproblems](https://www.texmacs.org/joris/certeigen/certeigen.html).
  FLINT's `acb_mat_eig_simple` supplies this validation algorithm; WolfSymb calls
  the library and exposes eigenvalue enclosures for simple spectra. See the
  [FLINT eigenvalue API](https://fredrikj.net/fdoc/html/acb_mat/eigenvalues.html).
  Approximate QR output alone is never marked certified. Multiple-spectrum
  certification and certified normalized eigenvectors are not exposed here.
- The LAPACK and SciPy contributors supply Hermitian divide-and-conquer solving,
  general/homogeneous generalized eigensystems and SVD. The ARPACK contributors
  supply implicitly restarted Arnoldi/Lanczos iteration through
  [SciPy's sparse interface](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html).
  These are backend calls, not new implementations of the underlying solvers.
- Awad H. Al-Mohy and Nicholas J. Higham (2009),
  [A New Scaling and Squaring Algorithm for the Matrix Exponential](https://doi.org/10.1137/09074721X),
  is the algorithm used by [SciPy expm](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.expm.html).
  Arb supplies its own rigorous matrix exponential for exact multiprecision input;
  mpmath supplies approximate multiprecision fallbacks.
- Matthias R. Gaberdiel, Dennis Kempel and Beat Nairz (2024),
  [AdS3 × S3 magnons in the symmetric orbifold](https://arxiv.org/abs/2412.02741),
  and their `HigherMagnonChecks.nb` motivate the Gram-matrix spectral workflow.
  Only selected source cells were read. The six-site Fourier/magnon benchmark is
  an authored analogue, not a reproduction of the paper's anomalous dimensions.

The [Stage 6 report](physics-stage6-report.md) records backend restrictions,
independent validation, failed benchmark attempts and matched Mathematica timings.

## Stage 7: ODE integration and shooting

- The SciPy contributors supply DOP853 (Dormand–Prince/Hairer implementation),
  implicit Radau IIA and BDF/NDF integration and their dense polynomials through
  [SciPy solve_ivp's solver classes](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html).
  WolfSymb wraps their low-level step interface, events and precision contracts;
  it does not claim these integrators as original algorithms.
- Àngel Jorba and Maorong Zou (2005),
  [A Software Package for the Numerical Integration of ODEs by Means of High-Order Taylor Methods](https://doi.org/10.1080/10586458.2005.10128904),
  motivates expression-DAG automatic-differentiation Taylor coefficients. The
  bounded recurrences and two-order trial here are independently implemented;
  this is not the authors' complete adaptive-order package.
- Fredrik Johansson and mpmath contributors supply the
  [Taylor ODE fallback](https://mpmath.org/doc/current/calculus/odes.html).
  WolfSymb calls `mpmath.calculus.odes.ode_taylor` (an internal API), adds dense
  defect checks and documents its elevated callback-precision requirement.
- Steven L. Brunton, Bingni W. Brunton, Joshua L. Proctor and J. Nathan Kutz (2016),
  [Koopman Invariant Subspaces and Finite Linear Representations of Nonlinear Dynamical Systems for Control](https://doi.org/10.1371/journal.pone.0150171),
  motivates exact finite polynomial lifting. Closure is tested explicitly;
  no truncated Carleman approximation is returned as an exact lift. SciPy and
  native FLINT/Arb matrix exponentials are reused (see Stage 6 credits).
- Single/multiple shooting uses classical boundary-residual and continuity
  constructions, composed with the existing root solver. The implementation's
  finite-perturbation amplification diagnostic is not a certified stability bound.
- Astrid Eichhorn, Zois Gyftopoulos and Aaron Held,
  [Quark and lepton mixing in the asymptotically safe Standard Model](https://arxiv.org/abs/2507.18304),
  supply the RG equations and parameter conventions motivating the authored
  20-state transcription. The source hash, preserved printed term, initially true
  stop predicate and deliberately reduced UV scope are recorded in the
  [Stage 7 report](physics-stage7-report.md); this is not a full paper reproduction.
- Wolfram Research supplies the independent comparisons. High-precision baselines
  use its documented [Extrapolation method](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html)
  with full-order dense interpolation; the failed stiff NDSolve attempts are not
  treated as valid timed results. No downloaded notebook code was executed.

## Stage 8: quadrature and numerical observables

- SciPy and QUADPACK contributors provide adaptive Gauss–Kronrod and weighted
  oscillatory integration through [scipy.integrate.quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.quad.html).
  QUADPACK: Robert Piessens, Elise de Doncker-Kapenga, Christoph Überhuber and
  David Kahaner (1983), *QUADPACK: A Subroutine Package for Automatic Integration*.
  WolfSymb adds contracts, local vector/complex caches and separate error evidence.
- A. C. Genz and A. A. Malik (1980),
  [Remarks on algorithm 006: An adaptive algorithm for numerical integration over an N-dimensional rectangular region](https://doi.org/10.1016/0771-050X(80)90039-X).
  The degree-seven rule is called through [SciPy cubature](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.cubature.html),
  with WolfSymb's elementary-DAG NumPy batch evaluator. This avoids a Python call
  at each symbolic sample; it is not a new cubature rule.
- Fredrik Johansson and mpmath contributors supply [tanh–sinh, Gauss–Legendre and oscillatory extrapolation](https://mpmath.org/doc/current/calculus/integration.html).
  Point quadrature estimates and extrapolated tails are not certified. Existing
  native Arb integration supplies the enclosure-preserving scalar expression path.
- B. C. Carlson (1995), [Numerical computation of real or complex elliptic integrals](https://doi.org/10.1007/BF02198293).
  The machine cosmology fixture calls SciPy's [elliprf](https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.elliprf.html)
  to evaluate complex complete elliptic integrals; MP uses mpmath.
- Andrea Cavaglià, Nikolay Gromov, Julius Julius and Michelangelo Preti,
  [Integrated correlators from integrability: Maldacena-Wilson line in N=4 SYM](https://arxiv.org/abs/2211.03203),
  provide the Curvature observable and cutoff prescription. The Laurent arithmetic
  and two-seed Bessel recurrence are independently authored here; downloaded code
  is never evaluated. A first transcription incorrectly grouped a factor of pi;
  the corrected formula is checked against source boxes, independent Wolfram
  coefficient arithmetic, the stored full source value, and precision refinement.
- Victor A. Rodriguez, [A Two-Dimensional String Cosmology](https://arxiv.org/abs/2302.06625),
  provides the elliptic conformal-block representation and region-one domain.
  Our explicitly labelled H=1 leading-block reduction is not the complete string
  cosmology wavefunction. Independent domain parameterizations agree.
- Wolfram Research supplies measured independent NIntegrate comparisons through
  the existing Wolfbook kernel. See the [Stage 8 report](physics-stage8-report.md)
  for matched tolerances, retained slower cases and failed timed attempts.

No new quadrature algorithm or GPU acceleration is claimed. Exact polynomial
moments, rational PV subtraction and integer Bessel recurrences are classical
methods integrated into the existing numerical workflow.

## Post-Stage-8 research candidates (not implemented)

The [27 October optimization review](physics-optimization-literature-2026-10-27.md)
records primary references and proposed adaptations for Johansson–Mezzarobba
quadrature rules, Townsend–Trefethen low-rank integration, Biscani–Izzo Taylor
compilation/events, Al-Mohy–Higham exponential actions, Massei–Robol block Krylov
error formulas, and the distinct Iserles–Maierhofer and Chen–Serkh–Bremer Levin
methods. It revisits Mangan's prime specialization and recent residue GEMM work
without counting already implemented methods as new contributions.

The accompanying probe calls existing mpmath/SciPy/WolfSymb routines and performs
an authored exact separable reduction. It does not implement those research
algorithms or establish new Mathematica speedups. Its source, accuracy checks,
environment and numerical results are linked from the review.

## Stage 9: exact constraints and local optimization

- FLINT contributors and Fredrik Johansson supply exact QQbar algebraic arithmetic,
  root isolation and real ordering through the existing WolfSymb algebraic engine.
  [FLINT QQbar documentation](https://flintlib.org/doc/qqbar.html).
  WolfSymb's rational sign-chart assembly and bounded integer enumeration are
  classical constructions; no new CAD algorithm is claimed.
- Dieter Kraft (1988), [A Software Package for Sequential Quadratic Programming](https://degenerateconic.com/uploads/2018/03/DFVLR_FB_88_28.pdf),
  DFVLR-FB 88-28, underlies the machine backend called through
  [SciPy SLSQP](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-slsqp.html).
  SciPy/NumPy contributors supply constrained least squares, Cholesky, nullspaces
  and symmetric spectra; mpmath contributors supply the multiprecision arithmetic.
  Projected damped Newton, KKT tests and Lagrangian tangent-space second-order
  tests are established methods, independently composed here. Weak active
  inequalities and rank/zero-mode ambiguities are left unresolved.
- David Andriot and Fabian Ruehle,
  [On classical de Sitter solutions and parametric control](https://arxiv.org/abs/2403.07065),
  provide the vacuum residual channels and admissibility inequalities. Our
  two-variable fixed-parameter slice is not a complete vacuum reconstruction.
- Shi Chen, Damian van de Heisteeg and Cumrun Vafa,
  [Symmetries and M-theory-like Vacua in Four Dimensions](https://arxiv.org/abs/2503.16599),
  provide the intersection matrix, F.H pairing and saved tadpole-27 flux example.
  Only a bounded integer scaling family of that pinned example is reconstructed;
  no full-lattice nonexistence or latest-version tadpole admissibility is inferred.
- Wolfram Research supplies independent Reduce, FindInstance, FindMinimum and
  RootReduce checks through the existing Wolfbook kernel. The
  [Stage 9 report](physics-stage9-report.md) records all timings, remaining slower
  cases, parameter restrictions and source hashes. Downloaded notebooks are read
  without execution. No borrowed source implementation or GPU acceleration is claimed.

## Historical Post-Stage-9 optimization review

The [Stage 9 optimization review](physics-stage9-optimization-review.md) records
an independently authored evaluator/cache prototype and its measured limits.
Architectural references are [CasADi's sparse symbolic/function code generation](https://web.casadi.org/docs/),
Felix Lenders, Christian Kirches and Andreas Potschka's
[trlib/GLTR implementation](https://arxiv.org/abs/1611.04718), and
Bartolomeo Stellato, Goran Banjac, Paul Goulart, Alberto Bemporad and Stephen Boyd's
[OSQP](https://stanford.edu/~boyd/papers/osqp.html). SciPy documents the available
[trust-region Hessian-vector interface](https://docs.scipy.org/doc/scipy/tutorial/optimize.html).
These are proposed adaptations; no CasADi, trlib or OSQP backend, new global
certificate, production cache change or GPU acceleration is delivered by this review.
Subsequent cache, structured-Hessian and vector-program implementations are credited
separately below; the historical review is not the current implementation status.

## Stage 10: rational differential systems and workflow integration

- Alin Bostan, Frédéric Chyzak and Élie de Panafieu (2013),
  [Complexity Estimates for Two Uncoupling Algorithms](https://arxiv.org/abs/1301.5414),
  describe cyclic-vector uncoupling and a fast variant. WolfSymb implements the
  elementary verified gauge construction and bounded cyclic-row search; it does
  **not** implement or claim their quasi-optimal complexity bounds.
- Marc Mezzarobba,
  [Rigorous Multiple-Precision Evaluation of D-Finite Functions in SageMath](https://arxiv.org/abs/1607.01967)
  and [NumGfun](https://arxiv.org/abs/1002.3077), provides the algorithmic lineage
  for rigorous scalar continuation and regular-singular connections. Stage 10
  reuses WolfSymb's existing `cpp/holonomic` engine and canonical logarithmic
  recurrence. Its new rational `Fraction` recurrence cross-checks that convention;
  it is not a second transport engine or a copy of Sage/ore_algebra code.
- FLINT/Arb and Fredrik Johansson supply complex-ball arithmetic, linear solves,
  and the matrix exponential already exposed in Stage 6. Constant systems use
  that backend, preserving rounding bounds when converting decimal midpoints.
  NumPy/LAPACK supplies fast midpoint condition diagnostics with an mpmath fallback;
  those diagnostics are explicitly not certified bounds.
- Damian van de Heisteeg,
  [Charting the Complex Structure Landscape of F-theory](https://arxiv.org/abs/2404.03456),
  supplies `CY3_periods.nb`. The selected first exponent family is reduced to
  `theta^4-z*(theta+1/5)*(theta+2/5)*(theta+3/5)*(theta+4/5)` with `z=3125*x`.
  Source hash and complete selected cells are in `physics_stage10_sources.json`.
  The canonical local basis is not identified with an integral topological basis.
- Earlier-stage source authors and numerical libraries remain credited above.
  The eight-workflow campaign composes those implementations; authored IBP,
  magnon, RG-event and Dirichlet-mode analogues are labeled and do not imply FIRE,
  supercharge-package or original-black-hole compatibility.
- Wolfram Research supplies independent high-precision `NDSolveValue` and
  `MatrixExp` comparisons through the existing Wolfbook kernel. Failed default
  solver/extrapolated results are excluded. Only authored benchmark code was
  evaluated; downloaded notebook sources were read without execution. No GPU,
  WolfNum, fast uncoupling implementation or universal Mathematica speedup is claimed.

## Post-roadmap numerical preparation

The [preparation/cache follow-up](physics-preparation-cache.md) uses independently
implemented weighted LRU eviction and Python `collections.OrderedDict` and
`threading.local`. It reuses the existing exact derivative engine, numerical DAG
lowering, mpmath contexts and SciPy solvers. It introduces no new optimization
algorithm and does not implement the CasADi/trlib/OSQP candidates discussed above.
Their existing attribution and the Stage 9 physics-source credits remain in force.
Wolfram Research provides the fresh independent FindMinimum timings via Wolfbook;
all benchmark expressions are authored fixtures. No external cache implementation,
GPU acceleration, solved-answer caching or weakened accuracy criteria is claimed.

## Structured Hessian follow-up

The [structured Hessian work](physics-structured-hessian.md) combines WolfSymb's
exact differentiation and dependency analysis with standard numerical methods.
No new optimization algorithm, GPU kernel, sparse Krylov implementation or
CasADi/trlib/OSQP implementation is claimed.

- SciPy contributors and LAPACK authors provide
  [banded Cholesky](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.cholesky_banded.html),
  [banded triangular solves](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.cho_solve_banded.html),
  [tridiagonal eigenvalues](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eigvalsh_tridiagonal.html)
  and [symmetric band eigenvalues](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.eig_banded.html).
  These compute the full requested spectrum; partial Ritz values are not used
  as a stability certificate.
- NumPy supplies dense array operations and the existing dense eigensolver fallback.
  mpmath retains multiprecision dense solving and curvature analysis.
- Wolfram Research supplies fresh FindMinimum comparisons through the existing
  Wolfbook kernel. The benchmark objectives are authored diagonal, coupled-chain,
  wider-band and dense quadratics, not replayed downloaded notebook code.

## Shared numerical vector programs

The [vector-program follow-up](physics-vector-programs.md) independently extends
WolfSymb's existing trusted-opcode Python generator to multiple outputs and an
iterative shared DAG traversal. It reuses identical symbolic nodes, without
algebraic reassociation or numerical answer caching. This is standard common
subexpression reuse, not a novel numerical optimization algorithm.

[CasADi's symbolic Function and code-generation architecture](https://web.casadi.org/docs/)
remains the architectural reference identified in the Stage 9 review (Joel A. E.
Andersson, Joris Gillis, Greg Horn, James B. Rawlings and Moritz Diehl). No CasADi
code, package backend, automatic-differentiation implementation or C-code generator
is incorporated here. Python supplies compilation of trusted generated opcodes;
mpmath supplies the existing machine/multiprecision scalar functions; Arb supplies
unsupported-head fallback. Existing SciPy/LAPACK optimization attribution remains
unchanged. Wolfram Research supplies fresh independent FindMinimum and N timings
through Wolfbook, using authored benchmark expressions only. No GPU was used.

## Derivative literature review: 27 October 2026

The [dated review](physics-derivative-literature-2026-10-27.md) distinguishes
implemented mechanisms from proposals. These references are credited for ideas
and evaluation criteria; no source code or backend from them was incorporated.
ArXiv references below were reviewed as preprints, without inferring publication
status or reproducing their reported performance.

- Barak A. Pearlmutter, [Hessian-vector products](https://doi.org/10.1162/neco.1994.6.1.147),
  Neural Computation 6(1), 147–160 (1994): foundational lineage for the proposed
  numerical HVP work, distinct from recent sparse recovery algorithms.
- Adrian Hill and Guillaume Dalle, [asdex](https://arxiv.org/abs/2610.12336v2),
  submitted 8 October 2026, v2 9 October: sparse differentiation pipeline reference.
- Alexis Montoison, Guillaume Dalle and Assefaw Gebremedhin,
  [sparse matrix coloring and bicoloring](https://arxiv.org/abs/2505.07308),
  first submitted 12 May 2025: coloring/recovery and neutral-color methods.
- Adrian Hill, Guillaume Dalle and Alexis Montoison,
  [illustrated sparse-differentiation guide](https://iclr-blogposts.github.io/2025/blog/sparse-autodiff/),
  ICLR Blogposts, 28 April 2025: author tutorial, with earlier AD/coloring lineage.
- Luca Thiede, Andreas Burger and Alán Aspuru-Guzik,
  [local molecular Hessian recovery](https://arxiv.org/abs/2609.24720v1),
  21 September 2026: exact sparse recovery under locality assumptions.
- Marcel F. Langer, Adrian Hill and Michele Ceriotti,
  [truncated sparse differentiation](https://arxiv.org/abs/2609.20510v1),
  17 September 2026: distinguishes exact sparsity benefits from truncation tradeoffs.
- Kevin Mu, Jesse Michel, William S. Moses, Shoaib Kamil, Zachary Tatlock,
  Alec Jacobson and Jonathan Ragan-Kelley,
  [sparse differentiation workshop contribution](https://popl24.sigplan.org/details/lafi-2024-papers/17/Sparse-Differentiation-in-Computer-Graphics),
  LAFI, 14 January 2024: dead-index elimination; scope assessed from the author abstract.
- William S. Moses and Valentin Churavy, Enzyme, NeurIPS 2020; William S. Moses,
  Valentin Churavy, Ludger Paehler, Jan Hückelheim, Sri Hari Krishna Narayanan,
  Michel Schanen and Johannes Doerfert, GPU differentiation via Enzyme, SC 2021:
  [official citations](https://enzyme.mit.edu/). Compiler-level differentiation is
  a future option, not a capability added to WolfSymb by this review.

CasADi remains architectural inspiration for shared function generation as credited
above. SparseMatrixColorings, asdex/JAX and Enzyme are not new dependencies. Exact
nonzero preservation, arbitrary-precision contracts and full curvature diagnostics
remain unchanged. No GPU, WolfNum, new solver or new speed measurement is claimed.

## Native Hessian preparation follow-up

The [Hessian preparation change](physics-hessian-preparation.md) reuses WolfSymb's
existing C++ reverse-mode symbolic gradient in `cpp/expr/ops.cpp`. It batches
dependent entries in each row and preserves scalar fallback. Shared preparation
inspection reuses the vector-program traversal already credited above. This is
an integration of existing derivative and DAG mechanisms, not a new AD algorithm.

The recent ASD/coloring, Enzyme and molecular-Hessian papers in the dated review
remain research references: no sparse coloring, HVP backend, GPU code, external
source implementation or truncated derivative scheme is added here. Python and
existing numerical libraries retain their preceding attribution. Wolfram Research
provides fresh first/warm FindMinimum comparisons through the existing Wolfbook
kernel; benchmark expressions are authored, including a general dense rational
quadratic as a control for the earlier low-rank dense fixture.

## Dense affine gradient and storage follow-up

The [affine-gradient follow-up](physics-affine-gradient.md) applies the standard
identity `gradient(f)(x) = H x + b` only after exact affine syntax is established.
Its DAG proof and dense storage compaction are original integration code; no
external implementation is copied. Numeric products use NumPy `matmul`/`@` and
its available optimized BLAS backend ([official documentation](https://numpy.org/doc/stable/reference/generated/numpy.matmul.html)).
Existing SciPy Cholesky/eigensystem and Wolfram Research benchmark attribution
continues to apply. Full curvature checks remain in the public workflow.

This is not implementation of ASD/coloring, Enzyme, HVP or molecular truncation
algorithms from the literature review. No new GPU backend or WolfNum dependency
is added. Machine accumulation order can differ; arbitrary precision retains the
generic evaluator. The report records the conservative dispatch, cache budgets,
independent validation, first-use deficits and general dense controls.

## First-call traversal and layout follow-up

The [preparation follow-up](physics-preparation-traversal.md) applies standard
memoized iterative DAG traversal, implicit row-major indexing and exact-zero
elimination inside WolfSymb. Dependency-selected native differentiation and all
existing numerical backends retain their earlier attribution. No external source
implementation, new AD algorithm, GPU code or library dependency is introduced.
The report includes native-identical paired measurements, general dense/nonlinear
controls, original profile records and fresh Wolfram Research comparisons.
Sparse coloring, HVP and compiler/GPU methods in the dated review remain proposals.

## Bounded numerical graph-inspection reuse

The [inspection-reuse follow-up](physics-numeric-inspection.md) retains immutable
DAG inspection within explicit size limits and reuses it for lowering/accounting.
This is original integration of standard graph reuse, not a new differentiation
algorithm. Existing Python/NumPy/SciPy, mpmath, FLINT/Arb and Wolfram Research
attribution remains applicable. A Python `functools.reduce`/`operator.add` compiler
experiment was measured and rejected; it is an archived benchmark artifact only.
No new dependency, external source implementation, GPU backend or WolfNum path is
added. The report preserves the memory trade-off, noisy standalone measurements,
balanced audit, modern-method proposal status and remaining Mathematica deficits.

## Bounded native machine-arithmetic interpreter

The [machine-program follow-up](physics-machine-program.md) is original integration
of a conventional ordered instruction interpreter, using nanobind, C++ standard
library arithmetic and the existing CPython/FLINT/Arb lowering infrastructure.
It introduces no runtime compiler or dependency. Existing NumPy/SciPy, mpmath and
Wolfram Research attribution remains applicable. The report preserves the measured
crossover, cache accounting, portable exceptional/complex/precision fallback and
Mathematica workflow differences. No external source implementation was copied;
modern compiler AD, sparse coloring, HVP and GPU/WolfNum acceleration remain
separate proposals rather than claims for this change.

## Numerical round-two research and prospective attribution

The [body-based plan](physics-numerics-round2-plan.md) and [source/license ledger](physics-numerics-round2-literature.md)
credit Iserles–Maierhofer and Chen–Serkh–Bremer–Aubry for recent Levin methods;
Montoison–Dalle–Gebremedhin for sparse coloring/bicoloring; SciML/OrdinaryDiffEq and
BoundaryValueDiffEq contributors for stiff integration/collocation references;
Biscani–Izzo/heyoka for Taylor and event methods; Heinrich–Jones–Kerner–Magerya–Olsson–Schlenk/pySecDec
for distributed integration and median lattice QMC; PRIMME contributors for
preconditioned partial spectra; Veltz/BifurcationKit for continuation; and the
SciPy, HiGHS, RipQP and Ipopt projects for their distinct numerical capabilities.
The ledger also credits Al-Mohy–Higham matrix-function actions,
Nakatsukasa–Sète–Trefethen AAA approximation and the deferred Weigel–Riemer–Stoll
2026 tensor-train exponential-integrator research.

**Status: proposals/reference review only.** No new external implementation or
runtime dependency is introduced by this documentation unit. Existing implemented
backend credits remain unchanged. Future adaptations must add exact source
revisions, affected files, applicable license/NOTICE text and local validation in
the same commit as the implementation; citing a paper alone is not a license to
copy its accompanying software. Read-only notebook receipts identify corpus
provenance without redistributing the original notebook bodies.


## Round-two R1: ODE formulations and Taylor prefix reuse (27 October 2026)

Implemented in `numerics/ode_equations.py`, `ode.py`, `ode_script.py` and
`ode_taylor.py`; validation, limitations and measured results are in the
[R1 report](physics-round2-r1-ode-formulations.md).

- David Andriot, *Phantom matters*, [arXiv:2505.10410v2](https://arxiv.org/abs/2505.10410v2)
  (2025), ancillary `Solutions.nb`, virtual reader cell 3: mathematical equations
  and parameter values for the authored short-interval cosmology fixture in
  `tests/benchmarks/physics_round2_r1.py` and `.wl`. The notebook program, plots and
  fit code were not copied or executed; the archive remains read-only. This is a
  validation fixture, not a full reproduction of the paper's trajectory.
- Partial-pivot LU, row equilibration, inverse-norm conditioning and backward
  residual checks are established numerical linear algebra. See E. Anderson
  et al., *LAPACK Users' Guide*, third edition (1999),
  [linear-equation factorizations](https://netlib.org/lapack/lug/node38.html).
  The small context-generic implementation is original Python; it does not copy
  or call LAPACK code. Inverse columns are triangular solves used only to measure
  conditioning; the RHS is solved with LU, never multiplied by a formed inverse.
- Existing SciPy DOP853/Radau/BDF, mpmath Taylor fallback and WolfSymb's exact
  linear solver/formal Taylor recurrence retain their earlier credits in this
  ledger. The new local Taylor iterator extends a computed coefficient prefix
  instead of recomputing it at a higher trial order. This is an implementation
  optimization, not a claim of a new Taylor integration algorithm.
- No new package was added or third-party implementation code copied. Modern
  algorithms/projects in the [round-two literature ledger](physics-numerics-round2-literature.md)
  remain proposals unless separately marked implemented; this unit does not
  implement Rosenbrock/W, sensitivities, sparse coloring or GPU acceleration.

## Round-two R2: numerical observables, fitting and interpolation (27 October 2026)

Implemented in `numerics/fitting.py`, `observable_optimize.py`, `interpolation.py`,
`optimize.py` and the ODE/script adapters. See the
[R2 report](physics-round2-r2-observables.md) for checks, timings and limitations.

- Linear least squares uses **SciPy 1.18.1** `linalg.lstsq(lapack_driver="gelsd")`
  and **mpmath 1.3.0** SVD, existing optional dependencies. Credit the SciPy,
  LAPACK and mpmath contributors; see [GELSD adapter documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.lstsq.html).
  Singular values, rank and conditioning are retained. Reusing the evaluated
  linear design for final residuals is a local implementation optimization,
  not a new factorization method. Normal equations are not used.
- Bounded nonlinear least squares calls SciPy's trust-region reflective backend.
  Credit M. A. Branch, T. F. Coleman and Y. Li, *A Subspace, Interior, and Conjugate
  Gradient Method for Large-Scale Bound-Constrained Minimization Problems*,
  SIAM J. Sci. Comput. 21(1), 1–23 (1999), and the implementation contributors;
  [SciPy's method notes and references](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html).
  This unit uses the dense machine route, not a new sparse or MP TRF implementation.
- Shape-preserving interpolation independently implements the published weighted
  harmonic slopes of F. N. Fritsch and J. Butland, *A method for constructing
  local monotone piecewise cubic interpolants*, SIAM J. Sci. Comput. 5(2),
  300–304 (1984), [doi:10.1137/0905021](https://doi.org/10.1137/0905021),
  and the endpoint convention described by C. Moler, *Numerical Computing with
  MATLAB* (2004). The [SciPy PCHIP method description](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.PchipInterpolator.html)
  supplied the formula/reference trail and an independent machine control.
  No SciPy source code was copied. Complex PCHIP is rejected.
- Local Newton/Lagrange polynomials, cubic Hermite pieces, analytic integration
  of power polynomials, and bounded finite-difference stencils are established
  methods implemented locally. Two-step discrepancies and Hessian skew are
  estimates, never certified derivative bounds. Wolfram's
  [Interpolation documentation](https://reference.wolfram.com/language/ref/Interpolation.html)
  and authored Wolfbook comparisons guide the limited conversion conventions;
  no proprietary implementation is reproduced or claimed known.
- The short cosmology EOS/fit/maximum control extends the R1 mathematical fixture
  credited to David Andriot, [arXiv:2505.10410v2](https://arxiv.org/abs/2505.10410v2).
  It samples 16 points in e-fold time on [-1/4,1/4] and fits against exp(time).
  This authored composition is not the notebook's full trajectory, original
  sampling grid or published best-fit result.

No new package or third-party source port is included. Existing SciPy BSD-3-Clause,
mpmath BSD and bundled LAPACK notices continue to apply to their distributed
packages; dependency use is distinct from copying code into WolfSymb. Modern
R3–R10 candidates in the literature ledger remain proposals, including GPU work.

## R2 performance follow-up (27 October 2026)

`numerics/fitting.py`, `interpolation.py` and `values.py` now batch trusted design
arithmetic and local Newton polynomial preparation/integration, reduce scalar
conversion overhead and retain full public results. Credit **NumPy 2.5.4** and
its contributors; [broadcasting documentation](https://numpy.org/doc/stable/user/basics.broadcasting.html)
is the implementation reference for compiled array operations and temporary-memory
tradeoffs. NumPy remains optional for interpolation and is already used through
the machine SciPy fitting dependency. Its BSD-3-Clause notices remain with the
distributed package. No NumPy source was copied or ported. GELSD, mpmath SVD and
Newton/Lagrange methods remain as credited above; this is not a new numerical
algorithm. See [measurements and validation](physics-r2-performance.md), including
remaining Mathematica gaps, bounded batching and complex/domain regressions.

## R3a polynomial events (27 October 2026)

`numerics/ode_events.py`, `ode.py` and `ode_equations.py` add bounded polynomial
composition/isolation, multiplicity and explicit detection/fallback metadata.
Credit Biscani & Izzo, *Reliable event detection for Taylor methods in
astrodynamics* (2022), [doi:10.1093/mnras/stac1092](https://doi.org/10.1093/mnras/stac1092),
for event-isolation inspiration; heyoka is a reference, not a dependency/source port.
Credit Mourrain, Rouillier & Roy, *The Bernstein Basis and Real Root Isolation*,
MSRI 52 (2005), 459–478 ([primary text](https://library.slmath.org/books/Book52/files/24roy.pdf)),
for Bernstein/Descartes and de Casteljau methods. Integer-scaled subdivision and
bounded adapters are original local code. Existing WolfSymb/FLINT root_intervals
provides low-degree square-free isolation with its existing attribution/notices.
No external source was copied, no dependency was added, and no modern stiff
integrator is claimed implemented. See [scope, tests and raw comparisons](physics-r3-events.md).

## D1 MP stiff-method study (27 October 2026)

Research code and scope: [D1 report](physics-r3b-method-study.md). No production
MP stiff solver or new runtime dependency is introduced.

- **Roger Alexander**, *Diagonally Implicit Runge–Kutta Methods for Stiff O.D.E.'s*,
  SIAM J. Numer. Anal. 14(6), 1006–1021 (1977),
  [doi:10.1137/0714068](https://doi.org/10.1137/0714068): the SDIRK33 method.
  The algebraic root/tableau is implemented locally at working precision.
- **Christopher A. Kennedy and Mark H. Carpenter**, *Additive Runge–Kutta schemes
  for convection–diffusion–reaction equations*, Appl. Numer. Math. 44, 139–181
  (2003), [doi:10.1016/S0168-9274(02)00138-1](https://doi.org/10.1016/S0168-9274(02)00138-1):
  the implicit ARK4(3)6L[2]SA component. Exact rational coefficients are
  transcribed from the [official SUNDIALS ARKODE catalogue](https://sundials.readthedocs.io/en/latest/arkode/Butcher_link.html#c.ARKODE_ARK436L2SA_DIRK_6_3_4).
  Credit SUNDIALS developers for that maintained mathematical reference.
  This does not implement its embedded estimator, IMEX component or latest
  default method, and no SUNDIALS implementation source was copied.
- **John C. Butcher**, *Numerical Methods for Ordinary Differential Equations*,
  second edition (2008), and [implicit Runge–Kutta tutorial](https://www.math.auckland.ac.nz/~butcher/ODE-book-2008/Tutorials/IRK.pdf):
  collocation/order/stability foundations. The MP Gauss–Jacobi node construction,
  integrated Lagrange bases, dense polynomials and adapters are original local
  implementations of established mathematics, not a claim of a new method.
- **Fredrik Johansson and the mpmath contributors**, mpmath 1.3.0:
  MP arithmetic, Gauss–Jacobi nodes, numerical differentiation and pivoted LU.
  The study uses version-recorded private LU decomposition/substitution APIs
  for explicit factor reuse; residual/pivoting tests guard this research use.
  Existing BSD notices remain with mpmath; no dependency source was ported.
- **Astrid Eichhorn, Zois Gyftopoulos and Aaron Held**,
  [arXiv:2507.18304](https://arxiv.org/abs/2507.18304), for the RG equations.
  The earlier reviewed transcription is reused with two evolving couplings,
  frozen spectators, a UV gauge reduction and an explicitly disabled event.
  Neither a full notebook replay nor reproduction of a published result is claimed.
- **Wolfram Research**, Mathematica 15.0.1 and the
  [StiffnessSwitching](https://reference.wolfram.com/language/tutorial/NDSolveStiffnessSwitching.html)
  and [implicit Runge–Kutta](https://reference.wolfram.com/language/tutorial/NDSolveImplicitRungeKutta.html)
  documentation, for independent authored reference calculations and method
  contracts. No proprietary source or inferred implementation is reproduced.

SciML is a consulted reference, not a runtime dependency or measured competitor.
The current SUNDIALS catalogue's later ESDIRK defaults and the 2026 update paper
are literature leads, not algorithms claimed implemented by this packet.

## D2 opt-in multiprecision Radau (27 October 2026)

The [D2 report](physics-r3b-adaptive.md) documents the production adapter in
`numerics/ode_radau.py`, integration contracts and independent comparisons.
Credit **John C. Butcher** for Radau IIA collocation/order theory (the book and
primary tutorial cited above), and **Fredrik Johansson and the mpmath
contributors** for arbitrary-precision arithmetic, Gauss–Jacobi nodes and pivoted
LU. Collocation coefficient construction, dense step-doubling, bounded
simplified/full Newton and residual-checked factor reuse are original local
implementations of established methods. They are not a new numerical method.
The runtime uses mpmath 1.3.0 private LU helpers with explicit matrix/residual tests;
this is a dependency compatibility risk, not copied dependency source.

Credit **Eichhorn, Gyftopoulos and Held**, arXiv:2507.18304, for the source RG
system, reused through the reviewed Stage 7 transcription. The two-state frozen
spectator and twenty-state UV reductions disable the original event explicitly;
these controls do not reproduce the full Higgs workflow or a published result.
Credit **Wolfram Research** for independent Mathematica 15.0.1 calculations and
its [documented stiff extrapolation method](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html).
No proprietary implementation is reproduced. No new runtime dependency,
SciML/SUNDIALS source port, GPU algorithm or automatic stiff dispatch is added.

## D3 smooth sensitivities and inverse branches (27 October 2026)

`numerics/sensitivity.py` implements first forward variational equations
S'=f_y S+f_p and identity/parameter-dependent initial seeds. Credit the
**SUNDIALS/CVODES contributors** for the maintained
[forward sensitivity formulation and error-control discussion](https://sundials.readthedocs.io/en/latest/cvodes/Usage/FSA.html),
and **Francesco Biscani, Dario Izzo and heyoka contributors** for the
[variational ODE interface and initial-condition/parameter examples](https://bluescarni.github.io/heyoka.py/notebooks/var_ode_sys.html).
The equations are established mathematics; the WolfSymb augmented-state adapter
is original code. No CVODES/heyoka source, LLVM compiler or adjoint implementation
was ported. NumPy supplies machine tangent products; existing WolfSymb/SciPy/mpmath
backends integrate the equations with their existing notices.

`shooting.py` applies the ordinary multivariable chain rule to boundary and
continuity residuals, with a bounded exact-point cache. `inverse.py` applies the
implicit function theorem to a caller-declared monotone scalar branch, using the
existing root solver. Numerical derivative sampling is explicitly not a proof
of monotonicity or root uniqueness. These adapters are not claimed novel.
**Wolfram Research** receives credit for independent Mathematica 15.0.1
variational-equation controls. No proprietary implementation is reproduced.
See [D3 scope, validation and timings](physics-d3-sensitivities.md).


## D3 dense Taylor follow-up (27 October 2026)

Credit **Fredrik Johansson and the FLINT contributors** for the packed nfloat
arithmetic used by the existing native interpolant, now also used for repeated
Taylor dense queries through degree 256. See the
[primary nfloat documentation](https://github.com/flintlib/flint/blob/main/doc/source/nfloat.rst)
for representation and rounding behavior. Credit **Johansson and the mpmath
contributors** for the retained arbitrary-precision fallback. Horner evaluation
and constant-series specialization are established techniques, not novel methods.
The integration adapter and guards are original local code; no dependency source
was copied and no new runtime dependency or license was introduced.
**Wolfram Research** supplies the independent repeated Mathematica controls.
The [D3 follow-up](physics-d3-sensitivities.md#dense-taylor-optimization-follow-up--27-october-2026)
records full-output before/after timings, crossover costs and the remaining gap.


## Next-round research and live-runtime design (27 October 2026)

The [research register](physics-next-round-literature.md) credits Trevor Manz and
anywidget, Jupyter/ipywidgets, HoloViz/Panel, ipycanvas, Microsoft/VS Code, Patrick
Kidger and Diffrax, Romain Veltz and BifurcationKit, SciML, quadax,
GeometricIntegrators and SLEPc contributors for the interfaces and software
reviewed. Wolfram Research supplies behavioral/comparison references.

Recent algorithm candidates are attributed to Arieh Iserles and Georg Maierhofer
(accelerated Levin quadrature), Nicolas L. Guidotti, Per-Gunnar Martinsson,
Juan A. Acebrón and José Monteiro (randomized restarted Krylov), David Persson,
Tyler Chen and Christopher Musco (block-Krylov matrix-function approximation),
William Mitchell (AAAsmooth/AAAbudget), and Linus Balicki and Serkan Gugercin
(low-rank p-AAA). The register links primary sources and maturity/validation gates.
These are planning credits; this packet implements none of these methods, ports
no dependency source and introduces no new runtime dependency.

## N1 live output implementation (27 October 2026)

The bounded snapshot/coalescing API, file sink, script facade, browser adapter
and `WolfLiveWatch` bridge are original WolfSymb implementations. They reuse
WolfSymb's existing VisualSpec/WolfViz renderer rather than introducing another
plotting dependency. [Wolfbook and its contributors](https://github.com/vanbaalon/wolfbook)
are credited for the existing `WBPrint` replacement-output transport, verified
against the installed 2.10.1 extension (`resources/init.wl` and
`out/extension/execution/checkout.js`). The adapter calls that public facility;
no extension source is copied or modified.

The previously credited Jupyter/ipywidgets, anywidget and HoloViz work informed
separating snapshots, views and future controls. N1 does not implement their
comm/widget protocols, port their code or add them as dependencies. Playwright
and Chromium are used for browser validation through the existing development
tooling. The finite velocity-Verlet oscillator is a demonstration of reporting,
not a claim of a new integration algorithm. See the
[N1 report](physics-n1-live-output.md) for measured behavior and limitations.

## N2 persistent controls and worker ownership (27 October 2026)

The subprocess owner, bounded atomic command mailbox, checkpoint control state,
local-browser transport and UI are original WolfSymb code. The implementation
reuses the existing N1 canvas and WolfViz renderer, Python's standard library,
and existing Playwright/Chromium validation tooling; no third-party source is
ported and no new runtime dependency is introduced.

[anywidget AFM](https://anywidget.dev/en/afm/) (Trevor Manz and contributors)
informed the separation of model and view lifetime and cleanup. The
[Project Jupyter/ipywidgets async guide](https://ipywidgets.readthedocs.io/en/8.1.2/examples/Widget%20Asynchronous.html)
explains the busy-kernel messaging constraint. Microsoft's
[VS Code notebook API](https://code.visualstudio.com/api/extension-guides/notebook)
informs the remaining native renderer/extension messaging adapter. These primary
sources were checked again for this packet. N2 implements neither AFM nor Jupyter
comms and does not modify the external Wolfbook extension. See the
[host integration ticket](live-host-integration.md) and
[N2 report](physics-n2-live-controls.md).

The driven oscillator remains a finite velocity-Verlet demonstration. Its live
parameter changes affect future force evaluations; no new integrator, adjoint,
static-problem restart or Mathematica speed advantage is claimed.

## Isolated live-run adapter lab (27 October 2026)

The private companion extension, transport and compact data renderer are original
code. They implement the existing N2 protocol without copying Wolfbook code,
bundling WolfSymb/WolfViz, or introducing runtime package dependencies. Microsoft's
[Webview API](https://code.visualstudio.com/api/extension-guides/webview) informs
message passing, local resources, CSP and disposal; its
[extension-testing guide](https://code.visualstudio.com/api/working-with-extensions/testing-extension)
informs the separate Extension Development Host qualification gate. Node's test
runner and the existing Playwright/Chromium installation supply validation.
See the [private adapter README](../../tools/live-run-adapter-lab/README.md).
No Wolfbook release, Marketplace publication or extension installation occurred.

## Native adapter validation follow-up (27 October 2026)

The isolated lab now uses Microsoft's documented
[custom Extension Development Host test runner](https://code.visualstudio.com/api/working-with-extensions/testing-extension)
with the already installed Code executable. The original test harness uses real
VS Code APIs and a test-owned DOM driver; it adds no production eval/test command
and installs no extension. A separately selected Python environment supplies the
N2 workers. No Microsoft/Wolfbook source was copied. Native smoke coverage is
macOS ARM64 / VS Code 1.142.0; it does not qualify a Wolfbook or WolfSymb release.


## N3a accepted-step numerical jobs (27 October 2026)

- [SciPy DOP853 public solver API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.DOP853.html)
  and [RK45 API](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.RK45.html)
  supply the actual step implementations through the installed SciPy dependency
  (BSD-3-Clause). We call public `step()` and diagnostic attributes; no code or
  coefficients were copied or vendored. SciPy DOP853 credits E. Hairer, S. P.
  Nørsett and G. Wanner, *Solving Ordinary Differential Equations I: Nonstiff
  Problems*, and Hairer's original DOP853 implementation.
- RK45 uses the Dormand–Prince embedded pair: J. R. Dormand and P. J. Prince,
  “A family of embedded Runge-Kutta formulae”, JCAM 6 (1980), 19–26, as cited
  in SciPy's primary documentation. This packet is lifecycle/observation work,
  not a new integrator or implementation of a recently proposed algorithm.
- The authored wrapper adds immutable accepted states, bounded traces,
  checkpointed job control, revision-labelled scans and explicit partial results.
  The [delivery report](physics-n3-steppable-jobs.md) states unsupported features,
  measured overhead and the remaining Mathematica performance gap.


## N3b iteration observers (27 October 2026)

- The [SciPy minimize callback contract](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize.html)
  and [SLSQP interface](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-slsqp.html)
  define the machine minimizer's iteration boundary. SLSQP is Dieter Kraft's
  sequential least-squares programming method, already used by this project.
  We add a callback to the installed implementation, without copying solver code.
- [SciPy quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.quad.html)
  documents its QUADPACK implementation and error estimates; its cited source is
  Piessens, de Doncker-Kapenga, Überhuber and Kahaner, *QUADPACK* (1983).
  Our observer runs between completed explicit segments. It does not claim
  internal adaptive-panel access or a new quadrature algorithm.
- The root observer surrounds the existing portable damped Newton loop. Its
  diagnostic records and bounded live bridge are authored integration code.
  No new dependency, upstream code vendoring, or recently published numerical
  method is introduced. See [N3b evidence](physics-n3b-iteration-observers.md).


## N4a / D4a boundary-value collocation (27 October 2026)

- The installed [SciPy `solve_bvp`](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html)
  (BSD-3-Clause) supplies fourth-order collocation, residual control, damped
  Newton correction and cubic dense output. We call its public API. No solver
  source, coefficients or upstream tests were copied or vendored; no new
  dependency was introduced.
- Algorithmic references credited by that API: J. Kierzenka and L. F. Shampine,
  “A BVP Solver Based on Residual Control and the Matlab PSE”, ACM TOMS 27(3),
  299–316 (2001); L. F. Shampine, P. H. Muir and H. Xu, “A User-Friendly Fortran
  BVP Solver”, JNAIAM 1(2), 201–217 (2006); U. Ascher, R. Mattheij and R. Russell,
  [Numerical Solution of Boundary Value Problems for Ordinary Differential Equations](https://doi.org/10.1137/1.9781611971231),
  SIAM (1995). This integration does not claim a novel collocation algorithm.
- Owned callback arrays, conservative array/work budgets, independent sampled
  defect checks, guarded result evaluation and the analytic fixtures are authored
  integration work. [NDSolve documentation](https://reference.wolfram.com/language/ref/NDSolve.html)
  supplies the shooting reference configuration, not implementation code.
  The [delivery report](physics-n4a-collocation.md) distinguishes failed references
  and residual diagnostics from certified errors. Continuation and an MP method
  study remain open; no proposed modern continuation package is claimed as used.


## N4b / D4b one-parameter continuation (28 October 2026)

- Herbert B. Keller, *Lectures on Numerical Methods in Bifurcation Problems*
  (Springer, 1988), supplies the established pseudo-arclength framework. Romain
  Veltz and BifurcationKit contributors'
  [PALC documentation](https://bifurcationkit.github.io/BifurcationKitDocs.jl/dev/PALC/)
  informed the normalized metric, secant predictor and failed-step halving.
  These are method/design references; no Julia implementation or package is
  copied, vendored, installed or required.
- [AUTO-07p contributors](https://github.com/auto-07p/auto-07p) provide a reference
  for broader continuation capabilities, not the implementation used here.
  Branch switching, stability analysis and certified bifurcation discovery are
  not inferred from that reference.
- The installed SciPy `solve_bvp` remains the numerical collocation/Newton engine
  under its existing BSD-3-Clause dependency. Its Kierzenka–Shampine and related
  citations are listed under N4a above. The auxiliary integral constraint,
  independent spline-product quadrature, bounded records/cache and fixtures are
  authored integration work. No new dependency or upstream source port is added.
- The authored [Mathematica reference](../../tests/benchmarks/physics_n4b_continuation.wl)
  uses documented `NDSolveValue` shooting and `NIntegrate`; it is not a proprietary
  continuation implementation. See the [delivery report](physics-n4b-continuation.md)
  for scope, matched-output checks and timing limitations.


## N5a dyadic multiprecision dense output (28 October 2026)

- Fredrik Johansson and the FLINT contributors provide the existing arithmetic
  backend: [nfloat](https://flintlib.org/doc/nfloat.html) and
  [arf](https://flintlib.org/doc/arf.html). Fixed-precision packed storage and
  Horner evaluation were already used by WolfSymb. This packet adds exact
  mantissa/exponent transport and a bounded degree extension; it does not claim
  a new polynomial evaluation algorithm or correctly rounded nfloat arithmetic.
- mpmath contributors provide the represented binary points and context rounding.
  The Python Software Foundation/CPython contributors provide the public
  [integer native-byte API](https://docs.python.org/3/c-api/long.html), introduced
  in Python 3.13. The existing nanobind dependency provides the binding layer.
  Internal mpf tuple validation, resource guards, old-extension fallback and
  fixtures are authored integration work, informed by WolfSymb's existing
  native MP linear adapter. No upstream source is copied or newly vendored.
- Wolfram Research's [extrapolation method documentation](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html)
  informs the high-precision NDSolveValue reference configuration. Its
  Bulirsch–Stoer/Aitken–Neville lineage is a comparison method, not code ported
  into WolfSymb. No extra package or proprietary implementation is included.
- Tested dependency versions and the before/after/native source receipts are in
  the [N5a report](physics-n5a-dyadic-dense.md). Existing dependency licenses and
  notices remain in force; this packet introduces no new dependency.


## N5b prepared polynomial/rational Taylor kernels (28 October 2026)

- Francesco Biscani and Dario Izzo, [Revisiting high-order Taylor methods for
  astrodynamics and celestial mechanics](https://arxiv.org/abs/2105.00800) (2021),
  and [heyoka contributors](https://github.com/bluescarni/heyoka) provide the
  method/compiler reference for arithmetic graphs of Taylor coefficients.
  WolfSymb already used these recurrences in Python. This packet implements
  the supported real polynomial/rational subset in a prepared native evaluator;
  it does not port heyoka source, invoke LLVM/JIT, install heyoka or claim its
  arbitrary-head, event or performance capabilities.
- Fredrik Johansson and FLINT contributors provide the existing nfloat backend
  and [reverse dot product](https://flintlib.org/doc/nfloat.html) used for
  coefficient convolutions. Tested with FLINT 3.6.0; current online documentation
  may describe a later development release. The adapter uses approximate point
  arithmetic, extra working bits and a conservative cancellation fallback, not
  directed rounding or certified enclosures.
- Program validation, bounded incremental jets, context-sensitive preparation,
  graph-based dispatch, cancellation recovery and analytic controls are authored
  integration work. The N5a CPython/mpmath/nanobind transport credits above still
  apply. No third-party source is copied, newly vendored or installed.
- Wolfram Research's NDSolveValue and documented extrapolation method provide
  independent comparison workflows, with accuracy gates and bounded failures.
  See the [N5b report](physics-n5b-taylor-kernel.md) for provenance and limitations.

## N5c native Radau linear algebra (28 October 2026)

- Fredrik Johansson and FLINT contributors supply `nfloat` arithmetic, pivoted LU,
  precomputed-factor solves and matrix operations: [nfloat](https://flintlib.org/doc/nfloat.html),
  [generic matrices](https://flintlib.org/doc/gr_mat.html). Tested library: FLINT
  3.6.0. Existing dependency licensing/notices apply; no upstream source was copied
  or newly vendored. This is native use of an existing algorithm, not a novel LU.
- WolfSymb's authored adapter assembles the Radau iteration matrix in the portable
  rounding order, owns the matrix/factors, checks an approximate inverse and
  conditioning estimate, and audits each rounded correction in native arithmetic.
  Approximate checks are not a certificate. The portable mpmath LU fallback and
  Butcher/Radau collocation credits from D2 continue to apply.
- CPython's public integer-byte APIs, mpmath point representation and nanobind
  supply N5a's reused dyadic bridge. No decimal or binary64 conversion is inserted
  into this native linear path.
- [SciPy Radau](https://github.com/scipy/scipy/blob/main/scipy/integrate/_ivp/radau.py)
  is a design reference for a future stage-transformed solver, not an implementation
  dependency of this MP path. No SciPy implementation source was copied.
- Mathematica `NDSolveValue` is a separately run benchmark reference through an
  existing Wolfbook kernel. It is neither bundled nor called by the native solver.
  See the [N5c report](physics-n5c-radau-native.md) for measured scope and limitations.

## N5d native Radau stage and dense arithmetic (28 October 2026)

- Fredrik Johansson and the FLINT contributors supply [arf arithmetic and arf_sum](https://flintlib.org/doc/arf.html).
  Tested dependency: FLINT 3.6.0. Existing notices/licenses continue to apply.
- WolfSymb's authored adapter owns stage buffers and dense coefficient arrays,
  implements the existing Radau stage expressions and Horner evaluation in their
  original rounding order, and provides bounded resource/fallback handling. This
  is not a new Radau method or a claim of certified global ODE accuracy.
- The [mpmath 1.3.0 source](https://github.com/mpmath/mpmath/blob/1.3.0/mpmath/libmp/libmpf.py)
  informs the conservative exponent-spread gate for compatibility with `fsum`.
  Original-operation tests use the existing Python implementation as a reference.
  No mpmath or FLINT implementation source was copied or newly vendored.
- Butcher/Radau collocation and mpmath quadrature credits from D2, the CPython/mpmath/
  nanobind dyadic bridge credits from N5a, and the N5c native LU credits still apply.
- Mathematica is a separate benchmark reference through the existing Wolfbook
  kernel, not a solver dependency or bundled component. See the
  [N5d report](physics-n5d-radau-stages.md) for benchmark scope and remaining Python work.


## N5e guarded Radau tableaux (28 October 2026)

- Shreyas Ekanathan, Oscar Smith and Christopher Rackauckas,
  [A Fully Adaptive Radau Method](https://arxiv.org/abs/2412.14362) (2024, revised
  2025), and OrdinaryDiffEqFIRK motivate precision/order-keyed tableau reuse.
  This packet does not implement their adaptive-order solver or embedded estimator.
- Fredrik Johansson and FLINT contributors supply existing [arf arithmetic](https://flintlib.org/doc/arf.html)
  (tested FLINT 3.6.0); mpmath still supplies Gauss–Jacobi nodes. Butcher/Radau
  collocation credits from D2 and the N5a CPython/mpmath/nanobind bridge apply.
  Existing dependency licenses/notices are unchanged.
- The shared nodal polynomial, synthetic division, guard bits, moment gates,
  immutable cache representation and resource/abort handling are authored work
  using classical algorithms. No third-party implementation source is copied,
  newly vendored or installed. Numerical checks are not certificates.
- Fabio Durastante and Mariarosa Mazza's [2026 stage-parallel low-rank method](https://doi.org/10.1007/s10915-026-03185-z)
  and BSD-3-Clause [SP_IRK.jl](https://github.com/Cirdans-Home/SP_IRK.jl) are credited
  research candidates only. Their algorithm/code is not implemented or bundled.
  The [research register](physics-next-round-literature.md#n5e-recent-radau-review-28-october-2026)
  also records Axelsson–Dravins–Neytcheva and Diffrax/Optimistix references.
- Mathematica NDSolveValue supplies an independent, separately executed benchmark
  through Wolfbook. Both remain outside the solver and distribution. See the
  [N5e report](physics-n5e-radau-tableau.md) for accepted and failed controls.


## N5f native ODE expression evaluation (28 October 2026)

- Fredrik Johansson and FLINT contributors provide existing [arf](https://flintlib.org/doc/arf.html)
  rounded addition, multiplication and division (tested FLINT 3.6.0). Existing
  dependency notices/licenses continue to apply.
- CPython public integer-byte APIs, mpmath represented points and nanobind provide
  the reused N5a bridge. Existing ordered DAG lowering supplies operand order and
  constants; symbolic differentiation supplies state-Jacobian expressions.
- The bounded native tape, per-solve preparation, selective dispatch, sparse
  derivative batching and fallback handling are authored integration work. No
  upstream source is copied, newly vendored or installed. This is not a new
  integration algorithm, JIT backend or certified computation.
- Mathematica NDSolveValue is a separate reference through the existing Wolfbook
  kernel; neither tool is bundled. See the [N5f report](physics-n5f-native-expressions.md)
  for measured scope and the remaining native factorization bottleneck.


## N5g native block triangular factors (28 October 2026)

- Robert E. Tarjan, [Depth-First Search and Linear Graph Algorithms](https://doi.org/10.1137/0201010),
  SIAM Journal on Computing 1(2), 146–160 (1972), supplies strongly connected
  components. The adapter uses an authored bounded traversal of represented
  matrix dependencies; no implementation source was copied.
- Timothy A. Davis's [SuiteSparse BTF](https://github.com/DrTimothyAldenDavis/SuiteSparse/tree/dev/BTF)
  is a structural design reference. WolfSymb does not link/copy BTF, perform its
  maximum-transversal step, or claim general sparse factorization support.
- Fredrik Johansson and FLINT contributors supply the existing nfloat LU, matrix
  products and precomputed-factor solves (tested FLINT 3.6.0). Existing licensing
  and the N5a dyadic-bridge credits apply. No dependency was added.
- Native block ownership, conservative dispatch, inverse zero-column handling and
  preservation of full original-matrix checks are authored integration work.
  This is a classical structural optimization, not the 2026 low-rank IRK method.
  Mathematica comparisons use the existing separate Wolfbook kernel. See the
  [N5g report](physics-n5g-block-factors.md) for scope and evidence.
