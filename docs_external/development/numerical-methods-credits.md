# Numerical methods: credits and provenance

This page records the methods and software used by the Stage-5 numerical workflows
and their acceleration follow-up (2026-10-27). See the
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
