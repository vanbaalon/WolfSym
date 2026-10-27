# Physics Stage 6 — spectra and matrix functions

Implemented 2026-10-27 after `cd49bac`. PW-06.1–4 are implemented within the
explicit backend boundaries below. Performance is measured, not universally ahead
of Mathematica. No GPU or WolfNum backend is used.

## Public behavior and algorithms

- `eigensystem` dispatches real symmetric/complex Hermitian arrays separately from
  general matrices. Results include normalized right eigenvectors, per-pair
  residuals/convergence, numerical clusters and conditioning where available.
  Python vectors are columns; script/Mathematica vectors are rows. Machine vectors
  use read-only NumPy storage, multiprecision vectors use `NumericArray`.
- Generalized `A v = lambda B v` uses Hermitian-definite LAPACK when applicable,
  otherwise homogeneous LAPACK solving. Alpha/beta are retained: beta zero means
  an infinite eigenvalue; alpha=beta=0 is an indeterminate pair and prevents
  successful completion. An inverse of B is never substituted.
- Machine sparse partial spectra use ARPACK with optional shift-invert. Sparse
  storage is retained, with explicit iteration budget and partial convergence.
  `SpectrumResult` returns the available pairs; convenience value/vector APIs
  raise on incomplete results. Actual iteration counts are unavailable from the
  backend and remain `None`.
- Exact higher-precision input uses native FLINT/Arb QR. General simple spectra
  also use Arb validation. Hermitian numerical clusters are reorthogonalized;
  residuals are checked after serialization. mpmath supplies fallbacks.
  `certified=True` exposes eigenvalue enclosures for exact simple spectra only;
  normalized point eigenvectors are not certified. Decimal midpoint rounding is
  included in public enclosure radii.
- `numerical_matrix_exp` supplies explicit numerical scaling/squaring, including defective Jordan matrices. SciPy supplies machine
  arithmetic, Arb the exact-input multiprecision/enclosure path, and mpmath the
  approximate-data fallback. The separate core `matrix_exp` API and exact script requests retain symbolic behavior.
- `numerical_rank` uses SVD with a recorded absolute threshold, distinct from exact
  `matrix_rank`. Its default is `max(shape)*10^(-digits)*largest_singular_value`.
  `report=True` returns singular values, tolerance and backend information.

The [reference guide](../reference/guide-numeric-spectra.md) documents output
layout, precision contracts, defaults, diagnostics and runnable examples. Converted
`N[Eigensystem[m],p]`, `N[Eigenvectors[m],p]`, `N[Eigenvalues[m],p]` and
`N[MatrixExp[m],p]` preserve numerical intent. Explicit machine matrix entries also
select numerics; machine input cannot be promoted to 50 digits. Exact eigensystems
and arbitrary Mathematica options outside this subset fail explicitly. The exact
cubic `Eigenvalues` restriction belongs to the separate algebraic/core work;
its explicitly numerical counterpart now works.

## Independent physics and mathematical validation

The [source manifest](../../tests/benchmarks/physics_stage6_sources.json) freezes
the read-only magnon source cell and its SHA-256. `HigherMagnonChecks.nb`, from
arXiv:2412.02741, constructs `S†S + Q†Q`. The notebook was never evaluated.
Our authored six-site analogue takes `Q=I-cyclic_shift` and `S=Q/2`, giving the
analytic spectrum `(5/4)*(2-2*cos(2*pi*k/6))`. This tests positivity and degenerate
Fourier subspaces, not the original orbifold anomalous dimensions. The separate
mass-stability analogue is the Hessian of
`V=x^2+(3/2)xy+y^2/2+3z^2/2+2t^2`; its eigenvalues include `(3-sqrt(10))/2<0`,
correctly identifying instability with a positive canonical kinetic metric.

Thirty new tests cover the cubic companion polynomial, complex conjugate modes,
Hermitian repeated eigenspaces through projector comparison, generalized finite/
infinite/indeterminate pairs, nonnormal conditioning, 15/50/80-digit defective
exponentials, certified enclosures, rank thresholds, sparse partial/empty
convergence, precision rejection, conversion, extreme scaling and abort cleanup.
The selected integration gate passes **516 tests**. One older compatibility-audit
test is excluded because its manifest still expects six Stage-4/5 functions to be
unsupported (HarmonicNumber, HurwitzZeta, BarnesG, EllipticTheta, FunctionExpand and
FindRoot). This exclusion does not hide a Stage-6 regression.

Six reference pages and their runnable examples, runtime help, the guide/index,
Mathematica package/table and editor completions are regenerated. The wider
reference coverage audit retains the previously recorded Stieltjes help gap and
six unrelated missing option examples. Two older `test_doc_findings` assumption
syntax expectations also remain outside this gate.

## Measured comparison

The authored [Wolfbook notebook](../../tests/benchmarks/physics_stage6.wb) runs the
[WL driver](../../tests/benchmarks/physics_stage6.wl) on the existing Mathematica
15.0.1 kernel. The [Python driver](../../tests/benchmarks/physics_stage6.py) and
[frozen results](../../tests/benchmarks/physics_stage6_results.json) check all 26
matched cases against Mathematica values and independent residuals/analytic
identities. Tests include dense matrices through 512x512, 80-digit matrices
through 16x16, and four sparse eigenpairs through dimension 8192.

Inputs are prepared outside timing. Both sides use warm public calls and medians
of five batches. WolfSymb timings include metadata construction and residual
validation. No solved-answer cache is used. Times are observations on a shared
Apple host; ratios are Mathematica / WolfSymb. Representative milliseconds:

| Case | Digits | WolfSymb ms | Mathematica ms | Ratio |
|---|---:|---:|---:|---:|
| companion | 80 | 2.240 | 0.189 | 0.08x |
| jordan-exp | 80 | 0.459 | 0.275 | 0.60x |
| dense-512 | 15 | 26.990 | 19.497 | 0.72x |
| dense-mp-16 | 80 | 21.764 | 6.061 | 0.28x |
| sparse-512 | 15 | 1.148 | 1.664 | 1.45x |
| sparse-4096 | 15 | 3.292 | 8.916 | 2.71x |
| sparse-8192 | 15 | 6.085 | 16.977 | 2.79x |

For sparse cases, both sides solve the same shift-invert problem. Mathematica
uses the reciprocal pencil `{I,A}`, then reciprocates its eigenvalues; this avoids
forming an explicit inverse and agrees with the analytic Dirichlet-Laplacian
spectrum. Its positive-definiteness warning is suppressed only for this matrix,
whose eigenvalues are analytically positive. The
[earlier direct Arnoldi attempt](../../tests/benchmarks/physics_stage6_sparse_arnoldi_attempt.json)
failed the independent accuracy checks and is excluded from speedup claims. A
banded-method attempt exceeded the short-batch budget and was cancelled; it
produced no accepted timing. The existing kernel was retained and returned idle.

Profiling removed per-eigenvalue context cloning and an all-pairs cluster scan,
vectorized normalization/residual calculations, selected LAPACK divide-and-conquer
for Hermitian dense matrices, and avoided constructing unused ball metadata for
multiprecision point vectors. Sparse comparisons beat the matched Mathematica
baseline on these workloads. Small/dense cases still trail Mathematica: Python
adaptation/reporting dominates small cases, and multiprecision vector normalization
and residual checks still run partly in Python. These are recorded follow-up
optimization targets, not a claim of blanket superiority.

## Boundaries and reproducibility

Generalized and sparse pencils above machine precision, sparse generalized partial
spectra, LinearOperator inputs, sparse matrix-exponential actions and certified
multiple-spectrum/normalized-vector output are unsupported. Small residuals are
not forward-error bounds for nonnormal matrices. `max_iterations` governs ARPACK
and each Arb QR precision attempt; LAPACK/mpmath do not expose the same budget.
Cancellation is cooperative around foreign calls, not inside a running library
routine. Optional NumPy/SciPy dependencies are imported only on use; exact imports
retain their previous behavior.

Run `python tests/benchmarks/physics_stage6.py --verify-only` against frozen
references, or omit the flag for new Python timings. Refresh Mathematica only by
running the authored notebook on an existing Wolfbook kernel. Run
`python -m pytest tests/unit/test_numerics_spectra.py` for the stage-specific gate.
Algorithm and library attribution is in the [credits](numerical-methods-credits.md).
