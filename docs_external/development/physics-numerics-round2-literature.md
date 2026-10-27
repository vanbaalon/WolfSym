# Numerical round two: algorithms, packages and attribution

Reviewed 27 October 2026 for the [next-round plan](physics-numerics-round2-plan.md).
This is a primary-source research shortlist, not an implementation announcement.
No package was installed, no external source was copied, and no paper's performance
claim is a WolfSymb benchmark. Existing numerical backends keep their previous
credits. “Recent” below describes the cited work or software development, not the
invention date of a classical algorithm.

## Methods worth testing now

| ID | Primary source and authors | Useful contribution | Proposed use; limits |
|---|---|---|---|
| L1 | Arieh Iserles and Georg Maierhofer, *An accelerated Levin–Clenshaw–Curtis method for the evaluation of highly oscillatory integrals*, 2024 preprint, revised 2025. [Paper](https://arxiv.org/abs/2404.11448v2), [method and experiments](https://arxiv.org/html/2404.11448v2) | Banded differential operators in a Chebyshev basis accelerate Levin collocation; the paper includes Fourier and Hankel examples. | R5: prototype an explicit amplitude/oscillatory-weight interface for finite panels and Bessel-type weights. Verify the supported differential-system assumptions, handle endpoints/tails separately, and retain ordinary quadrature fallback. Do not transfer a frequency-independent-cost claim to the whole Curvature calculation. |
| L2 | Shukui Chen, Kirill Serkh, James Bremer and Murdock Aubry, *An adaptive delaminating Levin method in two dimensions*, June 2025. [Paper](https://arxiv.org/abs/2506.02424) | Adaptive rectangular-domain collocation addressing stationary and resonance points. | R6 research branch after one-dimensional Levin. The present review covers the abstract/method description, not an independent proof audit or implementation. Nonrectangular domains need a justified transformation; singular amplitudes require separate treatment. |
| L3 | Alexis Montoison, Guillaume Dalle and Assefaw Gebremedhin, *Revisiting Sparse Matrix Coloring and Bicoloring*, 2025. [Paper](https://arxiv.org/abs/2505.07308), [SparseMatrixColorings](https://github.com/JuliaDiff/SparseMatrixColorings.jl) | Star/acyclic coloring, neutral-color postprocessing and bidirectional recovery for sparse derivative matrices. | R8: conservative structural patterns and complete compressed derivative recovery. Compare coloring/preparation cost against repeated evaluations. Dense Hessians cannot gain sparse compression; numerical zeros at one point are not structural zeros. |
| L4 | SciML developers, July 2026 [solver update](https://sciml.ai/news/2026/07/29/sciml_since_ode_v7/index.html); [OrdinaryDiffEq solver guidance](https://docs.sciml.ai/DiffEqDocs/v7.17/solvers/ode_solve/) | Current Rosenbrock/W-method, SDIRK and IMEX implementations; generic arithmetic provides a route beyond hardware double. | R3: compare a bounded MP Rosenbrock or SDIRK implementation with established methods before choosing coefficients. Rodas4PW and Rodas3d are recent software additions; their names do not imply arbitrary-precision correctness or suitability for every RG flow. SciML is initially an independent reference, not a mandatory Julia dependency. |
| L5 | SciML contributors, [BoundaryValueDiffEq](https://docs.sciml.ai/BoundaryValueDiffEq/dev/api/reexports/) and [MIRK methods](https://docs.sciml.ai/BoundaryValueDiffEq/v5.23/solvers/mirk/) | Defect-controlled collocation, sparse Jacobians, and separate boundary/interior derivative preparation. | R4: architecture and independent comparison for BVPs. First expose the already available SciPy collocation backend; then evaluate MP MIRK/FIRK where the corpus requires it. Collocation does not automatically supply event/reset semantics. |
| L6 | Francesco Biscani and Dario Izzo, [heyoka.py](https://bluescarni.github.io/heyoka.py/); *Revisiting high-order Taylor methods for astrodynamics and celestial mechanics* (2021), *Reliable event detection for Taylor methods in astrodynamics* (2022), both cited by the project | LLVM Taylor evaluation, variational equations, polynomial event handling and SIMD ensembles; documented MP support. | R3/R4: compare polynomial root isolation within accepted Taylor steps with endpoint-sign detection, and compare variational equations with finite-difference shooting. Taylor integration is already present in WolfSymb; JIT and the event machinery would be new. heyoka is not a generic implicit stiff solver. |
| L7 | G. Heinrich, S. P. Jones, M. Kerner, V. Magerya, A. Olsson and J. Schlenk, *Numerical Scattering Amplitudes with pySecDec*, CPC 295 (2024), 108956, [paper](https://arxiv.org/abs/2305.19768v2), [project](https://github.com/secdec-research/secdec) | Construction-free median lattice QMC and distributed, optionally GPU, evaluation of parameter integrals. | R6: compare randomized Sobol and median lattice sampling after domain/singularity preprocessing. The first implementation should use the existing SciPy dependency; pySecDec is a reference/optional external application. Sector decomposition and analytic regulators are a separate physics capability, not obtained merely by adding QMC. |
| L8 | Andreas Stathopoulos, James R. McCombs, Lingfei Wu, Eloy Romero and PRIMME contributors; [project and citation list](https://github.com/primme/primme) | Preconditioned standard/generalized Hermitian partial spectra, interior targets and singular triplets. | R7: optional benchmark challenger after extending SciPy's existing generalized sparse interface. Compare clustered modes, residuals, setup cost and memory. PRIMME does not solve arbitrary non-Hermitian QNM pencils. |
| L9 | Romain Veltz and BifurcationKit contributors, [project](https://github.com/bifurcationkit/BifurcationKit.jl) and its CITATION.bib | Pseudo-arclength and deflated continuation with Newton–Krylov correction, dense/sparse/operator formulations and periodic-orbit methods. | R4: prepared parameter continuation and fold handling. First implement a small residual-based continuation contract; no claim of complete bifurcation detection. Useful for parameter scans, not proof that every notebook needs this machinery. |

## Prefer existing dependencies where they fill the gap

- **Fitting and BVPs:** SciPy's [least_squares](https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html)
  supplies bounded local residual minimization and robust losses; [solve_bvp](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_bvp.html)
  supplies collocation with residual control. Use QR/SVD for models linear in their
  fit parameters. The observed cosmology fit is linear in `w0` and `wa`, so a new
  nonlinear optimization engine is unnecessary for that first fixture. These are
  machine backends; MP support needs its own implementation and validation.
- **Integration:** SciPy [cubature](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.cubature.html)
  already underlies the low-dimensional route. Its [qmc_quad](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.qmc_quad.html)
  provides independent randomized estimates for higher dimensions. Standard errors
  and confidence intervals are statistical evidence, not certified enclosures.
- **Sparse spectra:** [eigsh](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.eigsh.html)
  already supports generalized problems subject to stated symmetry/definiteness
  requirements. Extend the WolfSymb adapter before requiring another package.
- **Matrix-function actions:** [expm_multiply](https://docs.scipy.org/doc/scipy/reference/generated/scipy.sparse.linalg.expm_multiply.html)
  implements matrix-exponential actions, citing Awad H. Al-Mohy and Nicholas J.
  Higham (2011). This can avoid constructing a full dense exponential. The
  algorithm is established, not novel in 2026, and does not replace symbolic
  nilpotent exponentials in the monodromy notebooks.
- **Interpolation/surrogates:** [SciPy AAA](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.AAA.html)
  implements the 2018 rational approximation of Yuji Nakatsukasa, Olivier Sète and
  Lloyd N. Trefethen. Consider it for expensive sampled observables only after
  cubic/Hermite/PCHIP coverage. Detect spurious poles/Froissart doublets, use held-out
  samples, and expose approximation error separately. Training-sample agreement
  does not validate derivatives, integrals or poles between samples.
- **Linear optimization:** [HiGHS](https://highs.dev/) and its contributors provide
  LP, QP and mixed-integer solvers. An explicit linear/convex subset is more useful
  initially than claiming general `NMinimize` parity. Preserve feasibility,
  primal/dual residuals and returned bounds. Continuous near-integer solutions
  are not integer feasibility proofs.
- **MP optimization research:** [RipQP](https://github.com/JuliaSmoothOptimizers/RipQP.jl)
  supports linear/quadratic models and multiple floating-point systems. Study its
  precision strategy and regularized solves as a reference for R9. It does not
  itself fill WolfSymb's general nonlinear constrained-MP gap. [Ipopt](https://github.com/coin-or/Ipopt)
  is a useful separate machine-precision constrained-local benchmark; its filter
  interior-point lineage is credited to Andreas Wächter and Lorenz T. Biegler in
  the project's citation guidance. Neither package is integrated by this plan.

## Longer-term candidates, with explicit reasons to defer

**Polynomial/nonlinear eigenproblems.** SLEPc's [PEP](https://slepc.upv.es/release/documentation/manual/pep.html)
implements polynomial pencils and explains infinite eigenvalues and linearization
pitfalls. This is relevant to future QNM discretizations. The cells inspected in
`rotating_qBTZ_QNMs_Public.nb` instead show repeated linear solves and Hessian
spectra; that filename alone is not evidence for a polynomial-eigenproblem API.
Require a concrete source equation and acceptance pencil before this expansion.
Review PETSc/SLEPc build costs and selected-component licenses before integration.

**Tensor-train exponential integrators.** Rico Weigel, Tom-Christian Riemer and
Martin Stoll, [*Adaptive Krylov Methods for Low-Rank Exponential Integrators*](https://arxiv.org/abs/2607.11293),
July 2026, extend KIOPS/RK2EXPINT to tensor-train representations. This is a real
recent research direction, but no low-rank TT state/operator contract is present
in the reviewed WolfSymb workflows. Defer until an explicit tensorized workload
justifies truncation-error accounting. Sparse or structured matrices alone do not
establish low TT rank.

**Generic PDE/FEM and global nonconvex optimization.** The companion notebook's
finite-difference residual relaxation is genuine discretized-PDE evidence, but
it does not justify advertising general `NDSolve` PDE coverage. Likewise a handful
of global extrema calls do not justify an uncertified universal global solver.
Start with discrete operators and bounded LP/convex contracts; keep wider work
separate from this round's acceptance claims.

## Software license and credit ledger

These checks identify upstream notices, not a blanket permission to copy arbitrary
files or dependencies. Pin a release/commit and inspect the actual files before
any incorporation. Citation and software-license compliance are separate tasks.

| Software | Notice checked on 27 October 2026 | Planned relationship |
|---|---|---|
| SciPy | [BSD-3-Clause license](https://github.com/scipy/scipy/blob/main/LICENSE.txt), with bundled notices | Existing optional dependency; extend adapters and cite the specific algorithms/backends used |
| OrdinaryDiffEq | [MIT; Rackauckas, Ma, Julia Computing and contributors](https://raw.githubusercontent.com/SciML/OrdinaryDiffEq.jl/master/LICENSE.md) | Reference or separately evaluated backend; no source port yet |
| BoundaryValueDiffEq | [MIT; Rackauckas and contributors](https://raw.githubusercontent.com/SciML/BoundaryValueDiffEq.jl/master/LICENSE.md) | Collocation/defect-control reference; retain notices if adapting code |
| SparseMatrixColorings | [MIT; Dalle and contributors](https://raw.githubusercontent.com/JuliaDiff/SparseMatrixColorings.jl/main/LICENSE) | Prototype candidate; distinguish independent implementation from adapted source |
| heyoka.py | [MPL-2.0, Biscani and Izzo](https://bluescarni.github.io/heyoka.py/) | Optional benchmark/backend candidate; preserve applicable file notices and modification obligations |
| PRIMME | [BSD-3-Clause core; additional interface/test notices](https://raw.githubusercontent.com/primme/primme/master/COPYING.txt) | Optional backend comparison; do not treat bundled test code as uniformly BSD |
| BifurcationKit | [MIT; Veltz and contributors](https://github.com/bifurcationkit/BifurcationKit.jl/blob/master/LICENSE.md) | Continuation architecture reference; follow upstream CITATION.bib |
| HiGHS | [MIT](https://raw.githubusercontent.com/ERGO-Code/HiGHS/master/LICENSE.txt) | Prefer the existing SciPy route for the first bounded linear subset |
| RipQP | [MIT repository notice](https://github.com/JuliaSmoothOptimizers/RipQP.jl) | MP QP research reference; pin selected sources before any port |
| pySecDec | [GPLv3 declared in project metadata](https://github.com/secdec-research/secdec/blob/master/pyproject.toml) | Literature/reference or separately packaged external tool; no source copied into the Apache-2.0 core |
| Ipopt | [EPL-2.0](https://coin-or.github.io/Ipopt/LICENSE.html) | External machine optimizer comparison; no MP or integration claim |

For each delivered unit, record: algorithm authors/title/DOI or versioned arXiv;
upstream project and exact revision; whether work is inspiration, dependency use,
adaptation or copied code; affected WolfSymb files; retained license/NOTICE text;
local correctness and benchmark artifacts; and explicit unsupported regimes.
Update [numerical-method credits](numerical-methods-credits.md) **in the same
commit as the implementation**, with source comments at nontrivial adapted code.
A bibliography entry must never describe a proposed algorithm as implemented.


## R1 implementation disposition — 27 October 2026

R1 uses established small partial-pivot LU with row equilibration, numerical
conditioning/residual checks and existing integration engines. It introduces
interior branch joins, output normalization, explicit observables and local
Taylor coefficient-prefix reuse. No newly reviewed dependency or source code
was imported. The authored cosmology equations/parameters credit David Andriot,
*Phantom matters*, [arXiv:2505.10410v2](https://arxiv.org/abs/2505.10410v2),
ancillary `Solutions.nb`, reader cell 3. See the
[implementation report](physics-round2-r1-ode-formulations.md) and
[method credits](numerical-methods-credits.md) for affected files and validation.

## R2 implementation disposition — 27 October 2026

The fitting/interpolation references are now used: SciPy 1.18.1 GELSD and dense
trust-region reflective least squares; mpmath 1.3.0 SVD; an original implementation
of Fritsch–Butland/Moler PCHIP slopes; local Lagrange and Hermite polynomials and
analytic piece integration. Callback curvature is explicitly estimated using
bounded finite differences. Reusing the exact linear design eliminates a repeated
model-evaluation pass. No new dependency or copied upstream source is introduced.
See [R2 implementation and performance](physics-round2-r2-observables.md) and
[authors, software versions and affected files](numerical-methods-credits.md).
These are established baseline algorithms; the newer methods reviewed for
R3–R10 are not claimed implemented by R2.


## R2 performance follow-up disposition

The [performance follow-up](physics-r2-performance.md) uses NumPy 2.5.4 batching
around the established DAG, SVD and Newton/Lagrange algorithms. The
[primary broadcasting guide](https://numpy.org/doc/stable/user/basics.broadcasting.html)
informs array/memory design; no upstream source is copied. Machine batching and
cheaper scalar preparation are now implemented. Native MP thin factors and GPU
work remain experiments, not implemented algorithms. Full attribution and exact
runtime versions are retained in the method ledger and benchmark artifacts.


## R3a disposition — polynomial events

L6's polynomial event-isolation idea is now implemented in a bounded form; see
[R3a](physics-r3-events.md). It composes symbolic polynomial events with Taylor
dense pieces, rather than integrating arbitrary event equations as heyoka does.
Mourrain, Rouillier & Roy's [Bernstein/de Casteljau isolation](https://library.slmath.org/books/Book52/files/24roy.pdf)
supplies the interval algorithm; no source port or new dependency. Root isolation
certifies only frozen polynomial roots, not the true ODE trajectory. State resets,
ambiguous high-degree repeated clusters and all L4 MP stiff methods remain open.
Kværnø's [ESDIRK pairs](https://cds.cern.ch/record/848108/files/cer-002531442.pdf)
are an established primary-source comparison candidate for R3b; they are not yet
implemented or measured here, and low classical order is a concern at 80 digits.

## D1 study update (27 October 2026)

[D1 method study](physics-r3b-method-study.md) now implements research-only
Alexander SDIRK33, Kennedy–Carpenter ARK4(3)6L[2]SA's implicit component and MP
Radau IIA collocation. Exact rational/algebraic coefficients avoid silently
widening short decimal tables. Kværnø's pairs remain unimplemented. Independent
Wolfbook Automatic/StiffnessSwitching controls and a frozen-spectator two-state
RG reduction are measured; Julia/SciML is unavailable in the study environment.

The [current SUNDIALS catalogue](https://sundials.readthedocs.io/en/latest/arkode/Butcher_link.html)
records newer implicit/default methods than the exact-rational baseline chosen
here. Follow **Roberts, Aggul, Reynolds, Balos, Gardner & Woodward**, *New Time
Integrators and Capabilities in SUNDIALS Versions 6.2.0–7.4.0*, ACM TOMS 52(1)
(2026), [doi:10.1145/3797888](https://doi.org/10.1145/3797888), for later integration
and performance options. This primary project bibliography identifies the paper;
no claim is made to have implemented or benchmarked all its methods. The study's
measured dense-output bottleneck motivates adaptive order/step control, block
linear algebra and comparison with variable-order implicit extrapolation before
promising 50/80-digit production stiff solves. Mathematical/software credits and
source-port distinctions are in the [credit ledger](numerical-methods-credits.md).

## D2 implementation follow-through — 27 October 2026

[D2 MP Radau](physics-r3b-adaptive.md) implements the collocation candidate chosen
in D1, with sampled dense step-doubling, bounded simplified/full Newton and exact
factor keys. This implements established mathematics rather than claiming a new
2026 algorithm. Butcher and mpmath are credited in the
[numerical-methods ledger](numerical-methods-credits.md#d2-opt-in-multiprecision-radau-27-october-2026).

The [official Wolfram extrapolation tutorial](https://reference.wolfram.com/language/tutorial/NDSolveExtrapolation.html)
was rechecked on 27 October 2026. It documents explicit stiff extrapolation with
`Method -> {"Extrapolation", Method -> "LinearlyImplicitEuler"}`. D2 uses this as
a stronger independent comparison than relying solely on Automatic or
StiffnessSwitching. It is not an implemented WolfSymb method. The earlier
SUNDIALS/SciML leads remain candidates for subsequent sparse/large-system and
variable-order work; benchmarking them is still outstanding.

## D3 follow-through — 27 October 2026

The [CVODES forward sensitivity documentation](https://sundials.readthedocs.io/en/latest/cvodes/Usage/FSA.html)
and [heyoka variational ODE documentation](https://bluescarni.github.io/heyoka.py/notebooks/var_ode_sys.html)
were consulted for first-order parameter/initial-state sensitivities and the
importance of sensitivity error control. [D3](physics-d3-sensitivities.md) now
implements the simultaneous augmented equations through existing backends and
uses the resulting matrices in shooting. It does not implement CVODES staggered
correctors or heyoka LLVM/JIT, SIMD ensembles or higher variational orders.
These are reference/inspiration relationships, not source ports or new runtime
dependencies. Adjoint methods and event/reset sensitivities remain later work.
