# Recent linear-algebra methods worth testing in WolfSymb

Reviewed 26 October 2026. This is a shortlist of primary papers and author material,
not a claim that their speedups transfer to WolfSymb or this Apple M5 Max. The
[large-matrix follow-up](physics-stage3-scale-performance.md) supplies our own
measurements. Recommendations below are engineering inferences from those
measurements and the stated mathematical contracts.

## Highest-priority candidates

| Work | What is new/useful | Proposed WolfSymb experiment | Scope and qualification |
|---|---|---|---|
| **FiniteFieldSolve**, published 2024 | Compiles prime-dependent modular arithmetic and reuses information learned in initial modular reductions. The application is exact rational systems in amplitude bootstraps and integral reduction. | Compare fixed-prime specialized kernels with current FLINT/modular paths; reuse certified pivot/independent-row structure across reconstruction primes and parameter samples. Include compilation/setup cost. | Exact-arithmetic fit. Finite fields themselves are established; this is a recent implementation strategy. Existing WolfSymb already uses modular/Dixon/interpolation methods, so measure the additional benefit rather than relabel existing algorithms as new. [Paper](https://arxiv.org/abs/2311.01671), [published manuscript](https://www.osti.gov/servlets/purl/2576558). |
| **Integer matrix multiplication at various precisions using AMX and IFMA**, June 2026 preliminary version | Hardware-oriented integer multiplication across bit sizes, comparing limb, Karatsuba and CRT strategies. | Dispatch using both matrix dimensions and coefficient bit lengths; compare a packed integer representation and fused conversion with the current Expr-list interface. | The implementation targets **Intel** AMX/IFMA. It is not an Apple M5 backend. The transferable idea is precision-aware representation and dispatch, not the instruction implementation. [Author paper](https://www.texmacs.org/joris/amx/amx.html). |
| **Ozaki 2.5**, September 2026 preprint | Presents model projections (not measured hardware speedups) for conversion/deconstruction overhead in residue-based FP64 emulation, including convert-once workspaces and conversion/computation overlap. | Keep WolfNum residue/input buffers resident across products and solver updates; benchmark an entire sequence including setup and final conversion. | Hardware-specific modeling must be remeasured on Metal. This motivates a resident exact-buffer API; it does not prove a one-shot Python call will be faster. [Paper and artifacts](https://arxiv.org/abs/2609.09095). |
| **Analysis of Floating-Point Matrix Multiplication Computed via Integer Arithmetic**, 2025, revised May 2026 | Error analysis and slice selection for implementing floating-point products through integer products; identifies scaling-sensitive accuracy/performance behavior. | For future numerical stages, select precision/slices from requested accuracy and input scale; test adversarially scaled matrices as well as random inputs. | Numerical accuracy evidence is not an exact rational answer or an Arb enclosure. Retain separate exact, independently checked and certified contracts. [Paper](https://arxiv.org/abs/2506.11277). |

## Other promising directions

**AWE — Adaptive Weight Encoding**, September 2026 preprint, searches integer
encodings that need fewer low-precision tensor-core GEMMs. It is a concrete new
algorithmic direction for the integer-product layer, with applicability to residue
representations. A future experiment should compare encoding/reconstruction cost
and GEMM count together. Its FP4 implementation is not a drop-in replacement for
WolfNum's current Metal interface. [Primary paper](https://arxiv.org/abs/2609.24519).

**Ozaki Scheme II Is Fast on CPUs Too**, 2026 preprint, implements residue/CRT
multiplication on Intel AMX and Arm SVE2-i8mm and compares it with a binary64 GEMM
backend. It reinforces the need for shape/precision-dependent CPU/GPU selection.
Its floating-point result accuracy is a different contract from arbitrary exact
rational matrix algebra; its Arm results do not establish an Apple M5 speedup.
[Primary paper](https://arxiv.org/abs/2609.27831).

**Parth**, SIGGRAPH 2025, selectively reuses fill-reducing orderings for sparse
Cholesky when sparsity patterns change locally. This fits repeated numerical
parameter sweeps and discretized differential problems in Stages 5–7. An initial
experiment should compare unchanged, locally changed and completely changed
patterns, charging symbolic setup separately. Reusing an ordering is distinct from
reusing an old numerical factorization. It does not solve indefinite/complex or
symbolic systems automatically. [Authors' publication page](https://research.nvidia.com/publication/2025-06_adaptive-algebraic-reuse-reordering-cholesky-factorizations-dynamic-sparsity).

**Randomized block Krylov without an explicit preconditioner**, 2025 preprint,
published in ETNA in 2026, develops a randomized block-CG method for positive-definite
systems. This is a candidate for large numerical positive-definite problems and
Gaussian-field sampling in future stages. Check residuals, convergence, precision
and failure cases; do not use it as an exact rank/nullspace decision procedure.
[Primary paper](https://arxiv.org/abs/2501.18717).

**AlphaEvolve**, 2025, reports a 48-multiplication construction for 4×4 complex
matrix products. That is an algebraic operation-count result, not a measured
speedup for our Expr-valued matrices. It could be tested as an exact Gaussian-rational
block kernel after verifying the published tensor identity and measuring additions,
coefficient growth and allocations. It has lower immediate priority than reducing
representation costs. [Primary white paper](https://arxiv.org/abs/2506.13131).
The August 2026 follow-up improves an asymptotic matrix-multiplication exponent
bound; it is valuable research but does not establish a useful crossover at our
128–512 matrix sizes. [Primary paper](https://arxiv.org/abs/2608.16884).

## Concrete implementation order

1. **Packed exact matrix storage and batched operations.** Measure input packing,
   native arithmetic and Expr result materialization separately. Preserve the list
   API, with an explicit reusable packed object for multi-operation workloads.
   The local buffer-only GPU/FLINT probes and public API timings show that changing
   just the multiplication kernel cannot remove representation costs.
2. **Resident WolfNum products with a proved exact input range.** Begin with bounded
   integer matrices and exact reconstruction, retain buffers across several products,
   and require a full public-workflow speedup including first-call setup. The current
   larger probe is promising but is not an integrated backend measurement.
3. **Prime-specialized modular blocks and structure reuse.** Use deterministic
   exact residual/certificate checks after reconstruction. A modular rank profile
   can suggest structure; unlucky primes or parameter values must trigger fallback,
   not silently change rank or discard equations.
4. **Sparse ordering reuse and block Krylov for the numerical stages.** Introduce
   these only with explicit domain/precision/convergence contracts and numerical
   fixtures that match their hypotheses.
5. **Alternative bilinear/limb encodings.** Evaluate AWE/AlphaEvolve-inspired kernels
   only after representation costs are controlled. Compare end-to-end time and
   intermediate bit growth, not just multiplication counts.

The subsequent [dot implementation and measurements](physics-stage3-dot-performance.md)
implement the first two representation ideas on the CPU: immutable packed storage,
precision-dependent exact GEMM, fixed compile-time primes, reusable residue planes
and deterministic CRT reconstruction. This transfers the implementation principles;
it is not an implementation of the papers' NVIDIA/Intel kernels or a new GPU solver.
Prime-specialized *linear solving*, sparse ordering reuse, randomized Krylov and
alternative bilinear kernels remain proposed future experiments. The small parameter
solver now uses FLINT fraction-free polynomial matrices, an established method.
Dixon lifting, CRT reconstruction, block Wiedemann and classical sparse reorderings
are established methods; they should not be advertised as recent inventions.
