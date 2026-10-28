# Research register for live calculations and the next numerical round

Reviewed 27 October 2026 against baseline `d7faec0`. See the
[delivery plan](physics-next-round-plan.md) and [live-canvas design](live-calculation-canvas-design.md).
These are source-backed design decisions and experiments, **not new implementation
or benchmark claims**. The earlier [numerical research register](physics-numerics-round2-literature.md)
remains the record for D1–D10; established methods are not relabelled novel.

## Live scientific interfaces: reuse the model, retain WolfViz

| Source and credit | Relevant evidence | Decision |
|---|---|---|
| Trevor Manz and anywidget contributors: [AFM](https://anywidget.dev/en/afm/), [widget communication](https://anywidget.dev/en/jupyter-widgets-the-good-parts/) | Portable front-end modules, separate model/view lifetime, state/messages and cleanup. | Best first optional Jupyter adapter candidate. Reuse the existing renderer; verify actual Wolfbook support independently. Use a host-neutral run protocol so this is not a mandatory numerical dependency. |
| Project Jupyter/ipywidgets contributors: [asynchronous widgets](https://ipywidgets.readthedocs.io/en/8.1.2/examples/Widget%20Asynchronous.html), [messaging specification](https://jupyter-client.readthedocs.io/en/stable/messaging.html) | Busy execution and event-loop integration affect control delivery; messaging and evaluation are distinct concerns. | Explicit safe points and independent dispatch. Merely displaying controls does not establish that a blocking solver can receive changes. |
| Microsoft/VS Code contributors: [notebook API](https://code.visualstudio.com/api/extension-guides/notebook) | Notebook output rendering and host messaging interfaces. | Use to define an integration ticket and capability test. The local .ws editor extension is not the full Wolfbook host. |
| HoloViz/Panel contributors: [async callbacks](https://panel.holoviz.org/en/docs/latest/how_to/callbacks/async.html) | Async application updates and UI callback patterns. | Architecture/reference example; do not introduce an independent dashboard server or replace WolfViz in the first milestone. |
| ipycanvas contributors: [animation and batched drawing](https://ipycanvas.readthedocs.io/en/latest/animations.html) | Batching drawing commands reduces communication overhead. | Batch patches/series and cap rendering rate. Retain existing scientific figure/export semantics rather than making all output an unstructured bitmap canvas. |
| Wolfram Research: [Monitor](https://reference.wolfram.com/language/ref/Monitor.html), [DynamicModule](https://reference.wolfram.com/language/ref/DynamicModule.html) | Useful behavioral references for progress and local interactive state. | Author matched progress/interaction fixtures. No proprietary code port or blanket Dynamic/Manipulate compatibility claim. |

## Numerical methods and project candidates

| Source / maturity | Useful idea and physics target | Decision and experiment |
|---|---|---|
| SciPy contributors; Kierzenka–Shampine lineage in [solve_bvp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html). Established. | Residual-controlled two-point BVPs, unknown parameters and analytic Jacobians. | **Adopt adapter first, N4.** Normalized modes and boundary layers; report interior and boundary residuals. This is a machine backend, not arbitrary-precision collocation. |
| Romain Veltz and BifurcationKit contributors: [project](https://github.com/bifurcationkit/BifurcationKit.jl), [pseudo-arclength method](https://github.com/bifurcationkit/BifurcationKitDocs.jl/blob/main/docs/src/PALC.md). Established method, maintained package. | Bordered Newton correction and continuation through folds; deflation as a possible later branch-discovery tool. | **Design/reference, N4.** Bratu first; Julia optional for comparison, not a required runtime. Deflation is not evidence of exhaustive branch discovery. |
| Patrick Kidger and Diffrax contributors: [manual stepping](https://docs.kidger.site/diffrax/usage/manual-stepping/), [adjoints](https://docs.kidger.site/diffrax/api/adjoints/). Maintained JAX package. | Explicit solver state and checkpointed derivatives; distinction between discretized-solver and continuous adjoints. | **Reference, N3/N6.** Start with controllable steppers, then scalar-objective gradients. No assumption that JAX autodiff or fixed floating-point kernels support WolfSymb exact/MP expressions. |
| SciML/LinearSolve contributors: [interface](https://docs.sciml.ai/LinearSolve/), [solver choices](https://github.com/SciML/LinearSolve.jl/blob/main/docs/src/solvers/solvers.md). Maintained package. | Prepared solver choices, structured factors, mixed precision and CPU/GPU alternatives. | **Reference, N5.** Existing WolfSymb refinement is already implemented. Study repeated coupled Radau factors/native MP kernels; measure conditioning, residuals, conversions and setup before dispatch. No borrowed speed factors. |
| Arieh Iserles and Georg Maierhofer: [accelerated Levin–Clenshaw–Curtis](https://arxiv.org/html/2404.11448v2), [2025 BIT publication](https://link.springer.com/article/10.1007/s10543-025-01079-4). Recent peer-reviewed method. | Banded Chebyshev operator structure and fast transforms reduce collocation cost for supported oscillators. | **Prototype, N7.** Scalar nonstationary phase first, then vector/Bessel weights. Measure across frequencies and retain explicit singular/stationary-point handling. General black-box integrands do not automatically supply the required oscillator structure. |
| Nicolas L. Guidotti, Per-Gunnar Martinsson, Juan A. Acebrón and José Monteiro: [randomized restarted Krylov](https://arxiv.org/html/2503.22631v5), revision 9 September 2026. Preprint; [HighFM project](https://gitlab.com/highfm/highfm). | Sketching reduces basis work for matrix-function actions. The paper supplies a C++20 implementation reference. | **Experiment, N8, after deterministic baseline.** Test nonnormal/ill-conditioned controls and multiple seeds. Restarted projected matrices still grow; memory/time must include them. HighFM's reported MKL setup is not an Apple/Metal portability result. License/build verification precedes any source reuse. |
| David Persson, Tyler Chen and Christopher Musco: [randomized block-Krylov matrix functions](https://arxiv.org/abs/2502.01888v2), 2025 revision. Research. | Reuse Krylov information when constructing low-rank approximations to matrix functions. | **Later experiment, N8/N9.** Heat kernels/thermal operators with actual compressibility. Do not substitute low-rank truncation for a general unitary propagator or a requested full exact matrix. |
| Awad H. Al-Mohy, Nicholas J. Higham and SciPy contributors: [expm_multiply](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.expm_multiply.html), 2011 method. Established. | Apply an exponential without forming its dense matrix. | **Adopt adapter first, N8.** Reference for time propagation and operator interfaces; distinguish this action problem from existing full matrix functions. |
| William Mitchell: [AAAsmooth and AAAbudget](https://arxiv.org/abs/2508.11169v1), August 2025 preprint. Recent research. | AAAbudget uses first derivatives to reduce rational-approximation construction work; AAAsmooth targets troublesome real-data poles. | **Prototype after baseline, N9.** D3 may supply useful derivatives for expensive observables. Include derivative acquisition cost, held-out validation, poles and branch changes. No guaranteed global error from sample fit. |
| Linus Balicki and Serkan Gugercin: [low-rank p-AAA](https://link.springer.com/article/10.1007/s10444-026-10330-7), published 8 July 2026. Recent peer-reviewed research. | Low-rank tensor structure in multivariate barycentric approximation. | **Defer until N9's 1-D contract succeeds.** Explore small parameter surfaces before high-dimensional claims; include sample generation and rank growth in cost. |
| Yuji Nakatsukasa, Olivier Sète, Lloyd N. Trefethen and SciPy contributors: [AAA](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.AAA.html), original 2018 method. Established. | Rational approximation with pole/residue information and doublet cleanup. | **Baseline, N9.** Compare existing cubic/Hermite/PCHIP as well; use a rational model only where it reduces total original solves at validated accuracy. |
| quadax contributors: [documentation](https://quadax.readthedocs.io/en/latest/), [project](https://github.com/f0uriest/quadax). JAX package. | Batched/differentiable adaptive quadrature, including pluggable derivative approaches. | **Reference/optional machine benchmark, N6/N7.** Do not infer MP/certification from differentiability, or confuse derivative-through-adaptation with the derivative of an exact integral. |
| GeometricIntegrators.jl contributors: [project documentation](https://juliagni.github.io/GeometricIntegrators.jl/stable/). Established geometric methods in a maintained library. | Symplectic/splitting/variational methods for long-time structured dynamics. | **Bounded feature, N10.** Separable Hamiltonians and fixed-step splitting first; long-time phase/invariant tests. Ordinary adaptive step changes do not automatically preserve symplecticity. |
| SLEPc contributors; Sakurai–Sugiura, Asakura et al., Yokota–Sakurai, Maeda–Sakurai–Roman: [NEPCISS](https://slepc.upv.es/release/manualpages/NEP/NEPCISS.html). Established contour methods. | Nonlinear spectral problems for resonances and frequency-dependent operators. | **Separate later gate.** Original nonlinear residuals and contour/refinement checks; do not call this generalized Hermitian eigensolving or promise that every enclosed mode was found numerically. PETSc/SLEPc build cost is substantial for an initial dependency. |

The new register adds live-runtime references, the 2026 Krylov revision, derivative-
assisted/low-rank rational approximation and geometric dynamics to the older
priorities. Existing PRIMME, pySecDec QMC, SUNDIALS and heyoka research remains in
the earlier register. They are not forgotten, but neither is a mandatory new
installation for the next UI/BVP packet.

## Research depth and practical constraints

The Levin review checked the method structure and stated asymptotic hypotheses,
including the nonstationary scalar case, rather than assuming all oscillatory
integrals have frequency-independent cost. The randomized Krylov review checked
the restart construction and implementation appendix; growing projected work and
remaining theoretical questions rule out an unconditional automatic replacement.
For AAAbudget and p-AAA, this pass reviewed primary abstracts/publication records;
full derivation and code/license review belong to their experiment packet, before
implementation. An inaccessible/empty HTML conversion is not a reviewed proof.

Small research experiments must answer a specific question:

- **Levin:** does banded preparation pay for repeated frequencies at the same
  achieved integral accuracy, including prep/transforms/special-function weights?
- **Adjoint:** at what parameter count do saved trajectories/recomputation beat
  the existing forward tangent solve for a scalar observable, without gradient
  instability? Use refined directional checks, not optimizer success alone.
- **Krylov:** does reduced orthogonalization still win after sketch construction,
  restart projected solves and independent accuracy checks on our hardware?
- **AAAbudget:** do fewer expensive observable evaluations outweigh the cost of
  acquiring derivatives? Test near resonances as well as smooth easy functions.
- **Low-rank p-AAA:** does the measured rank stay small on a useful parameter
  surface? Abort the study if sample and storage costs remove the benefit.

## Credit, dependency and source-reuse policy

This planning packet introduces no dependency or copied third-party source. It
credits algorithms to their authors and software to its maintainers. Before any
adapter/port lands, record the exact version or commit, upstream citation, license
file, local modifications, and whether the work is an original implementation of
a published method, a source adaptation, or a call to a dependency.

Directly checked license files: anywidget is [MIT](https://raw.githubusercontent.com/manzt/anywidget/main/LICENSE),
BifurcationKit is [MIT](https://raw.githubusercontent.com/bifurcationkit/BifurcationKit.jl/master/LICENSE.md),
and Diffrax is [Apache-2.0](https://raw.githubusercontent.com/patrick-kidger/diffrax/main/LICENSE).
Retain applicable notices when distributing code. Other candidate package licenses
and transitive dependencies must be checked at the selected revision before reuse;
public source visibility alone is not an integration decision. Existing SciPy,
FLINT, NumPy, mpmath and WolfViz notices continue to apply.

Prefer adapter reuse where it is sound and small. For novel algorithms, publish
a failed or negative experiment as such; it still informs the plan. No source
citation is evidence that an unimplemented feature is available or that WolfSymb
will match a paper's hardware-dependent speedup.


## N4 implementation update — 28 October 2026

N4a uses installed SciPy collocation. [N4b](physics-n4b-continuation.md) now adds
an authored one-parameter secant/arclength layer, informed by the BifurcationKit
PALC documentation reviewed on 28 October 2026 (documentation generated
22 October 2026). This adopts the established method, not BifurcationKit or AUTO
source/runtime dependencies. Bounded caching reuses only reference spline values
within one corrector. Broader branch discovery, stability and MP method studies
remain proposals. Other entries in this research register retain their stated
proposal/experiment status.


## N5a implementation decision (28 October 2026)

Profiling chose representation transfer before a new arithmetic algorithm.
The existing FLINT nfloat/Horner path formatted coefficients, arguments and
results as decimal text; CPython's public integer byte APIs and FLINT arf permit
exact dyadic transfer without that intermediate. The bounded implementation,
compatibility fallback, honest timing limitations and attribution are recorded
in [N5a](physics-n5a-dyadic-dense.md). This delivers the first N5 experiment only.
Taylor coefficient kernels and structured Radau factors still need separate
profiles and acceptance evidence; no SciML/LinearSolve code has been adopted.


## N5b implementation decision (28 October 2026)

The [N5b delivery](physics-n5b-taylor-kernel.md) retains the established Taylor
recurrences while moving real polynomial/rational coefficient convolutions to
FLINT nfloat reverse dot products. Biscani–Izzo/heyoka informs the prepared-graph
design; no LLVM backend or heyoka source is adopted. An ungated experiment found
inconsistent affine gains, so automatic dispatch requires a multiplication
convolution or reciprocal. Complex/transcendental kernels and structured Radau
factors remain separate work. The credit ledger records this narrower scope.

## N5c native linear algebra and subsequent migration (28 October 2026)

Profiling a 68-row MP Radau iteration matrix attributed about 94% of profiled
factor-plus-solve time to portable LU. The [N5c implementation](physics-n5c-radau-native.md)
therefore uses the already-linked FLINT `nfloat_mat_lu` and generic precomputed-LU
solve, with native matrix assembly and residual products. It does not introduce a
new LU algorithm. See the [FLINT nfloat documentation](https://flintlib.org/doc/nfloat.html)
and [generic matrix documentation](https://flintlib.org/doc/gr_mat.html); installed
FLINT 3.6.0 headers define the API actually compiled here. An approximate inverse
supplies conditioning and inverse-residual sanity checks; these are not interval
bounds or a verified solution certificate.

[SciPy's Radau implementation](https://github.com/scipy/scipy/blob/main/scipy/integrate/_ivp/radau.py)
provides a useful structural reference: its fixed three-stage method transforms
stage corrections into real and complex shifted systems. WolfSymb's variable
3..41-stage MP method needs its own transform-conditioning and residual validation
before adopting that reduction. This remains a design lead, not delivered code.
No SciPy source was copied. First migrate the remaining profiled stage arithmetic
and dense-output kernels; then evaluate structured transforms and Jacobian graph
blocks separately against the untransformed matrix at high precision.

## N5d arithmetic boundary (28 October 2026)

The [N5d adapter](physics-n5d-radau-stages.md) uses existing FLINT arf arithmetic and
`arf_sum`, with individual products rounded before summation, to preserve the
portable stage and dense arithmetic. This is a native implementation of existing
operations, not a new collocation or summation algorithm. See the
[arf reference](https://flintlib.org/doc/arf.html) and the installed FLINT 3.6.0 API.
Inspection of [mpmath 1.3.0's mpf_sum](https://github.com/mpmath/mpmath/blob/1.3.0/mpmath/libmp/libmpf.py)
showed that extreme exponent spreads can discard terms. The native adapter limits
the spread between canonical product exponents to twice the context bit precision;
otherwise it falls back to the portable computation. It does not silently replace
that behavior with a different summation result. No upstream implementation source
was copied. Structured stage transforms remain a separately qualified future method.


## N5e recent Radau review (28 October 2026)

| Primary source / project | Decision and next evidence |
|---|---|
| Ekanathan, Smith and Rackauckas, [adaptive Radau](https://arxiv.org/abs/2412.14362), December 2024 / revised May 2025; [OrdinaryDiffEqFIRK](https://docs.sciml.ai/OrdinaryDiffEq/dev/implicit/FIRK/) | Adopt bounded tableau reuse. Adaptive order and embedded estimates remain candidates; require accuracy-controlled dense output, startup/rejection accounting and precision sweeps before replacing step doubling. |
| Durastante and Mazza, [Stage-Parallel IRK Methods Via Low-Rank Matrix Equation Corrections](https://doi.org/10.1007/s10915-026-03185-z), published 18 February 2026; [SP_IRK.jl](https://github.com/Cirdans-Home/SP_IRK.jl) (BSD-3-Clause) | Promising larger-system prototype: decouple a perturbed stage system, then recover with a low-rank Sylvester correction. Require bounded MP Krylov/Sylvester solves, original-system residuals, conditioning and sparse PDE/nonlinear fixtures. Not implemented. |
| Axelsson, Dravins and Neytcheva, [stage-parallel preconditioners](https://doi.org/10.1002/nla.2532), online 2023 / 2024 issue | Candidate real stage preconditioner for an operator/Krylov backend; first demonstrate robust iteration counts and memory bounds against direct solves. Not implemented. |
| [Diffrax VeryChord](https://docs.kidger.site/diffrax/api/nonlinear_solver/) / Optimistix | Per-step linearization reuse is a useful comparison; WolfSymb already uses frozen Jacobians and factors. No new adoption or performance claim. |

[N5e](physics-n5e-radau-tableau.md) implements only guarded native tableau
construction and bounded reuse. Its shared nodal polynomial/synthetic division is
classical authored polynomial arithmetic, not an implementation of adaptive order
or low-rank stage correction. No project source is copied or installed. Stronger
methods remain explicit research gates rather than reasons to remove existing
accuracy/resource checks. Native RHS/Jacobian execution is the next migration
packet; stage reductions should be qualified separately.


## N5f execution boundary (28 October 2026)

[N5f](physics-n5f-native-expressions.md) implements a bounded native ordered
arithmetic tape and batched state-only Jacobians, using existing FLINT arf and
WolfSymb DAG lowering. It adopts no new solver algorithm. Prepared nonlinear
expression gains exceed whole-solve gains because guarded factor preparation
still dominates coupled controls. Automatic dispatch excludes small/affine RHS
graphs after mixed full-solve timing results. The N5e stage-parallel/low-rank
research gates remain the next structural optimization study, with no removal
of original-matrix residual or conditioning checks.


## N5g structural factorization (28 October 2026)

[N5g](physics-n5g-block-factors.md) uses [Tarjan's SCC algorithm](https://doi.org/10.1137/0201010)
(1972) to expose exact dependency blocks in represented iteration matrices.
[SuiteSparse BTF](https://github.com/DrTimothyAldenDavis/SuiteSparse/tree/dev/BTF)
is a design reference; its code, matching algorithm and library are not adopted.
The reduction is classical. It preserves the complete original-matrix inverse,
conditioning and rounded-correction checks. Automatic dispatch requires at least
three components after two-component whole-solve results proved inconsistent.
Irreducible stage transforms and the recent low-rank Sylvester method remain
separate research candidates; this packet does not implement either.
