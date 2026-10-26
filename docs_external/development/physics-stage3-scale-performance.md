# Stage 3 follow-up: slower cases, larger matrices and research directions

**New follow-up:** [automatic compact matrices, dot scaling and polynomial solves](physics-stage3-dot-performance.md), including 1024×1024 products and the `normal` materialization interface. The historical tables below are preserved.

26 October 2026. **24/24 mathematical benchmark comparisons pass; 246 regression
tests pass.** Dense products now run through 512×512, rank through 512×640, dense
solves through 256×256 with four RHS, and sparse solves through 4096×4096.
The all-workloads-faster goal remains open.

**Timing qualification:** a separate Python process was observed using roughly
760% CPU during the final runs. It was left untouched. Mathematica was rerun under
that shared load, but load is not controlled and the two systems use different
thread policies. The tables are observed results, not uncontended performance
certificates. Preserve earlier results and do not interpret small changes, or the
large variation in RREF/nullspace, as established algorithmic gains.
[Environment record](../../tests/benchmarks/physics_stage3_scale_environment.json).

## Original workloads after further optimization

Milliseconds, warm medians. “Prior” is the previous report's optimized WolfSymb,
not its initial slow adapter. Greater than one in the last column favors WolfSymb.
Prior/current timings span different load conditions.

| Task | Prior WolfSymb | Current WolfSymb | Current Mathematica | MMA / WS |
|---|---:|---:|---:|---:|
| dense-solve-64 | 0.924 | 1.106 | 1.464 | 1.32× |
| multiple-rhs-48x8 | 1.311 | 1.703 | 3.277 | 1.92× |
| sparse-tridiagonal-256 | 4.055 | 5.389 | 17.813 | 3.31× |
| rank-48x64 | 0.103 | 0.085 | 0.207 | 2.43× |
| nullspace-48x64 | 4.018 | 4.133 | 4.879 | 1.18× |
| rref-48x64 | 3.986 | 4.189 | 6.190 | 1.48× |
| determinant-48 | 0.310 | 0.319 | 0.645 | 2.02× |
| dot-48 | 0.336 | 0.309 | 0.054 | 0.18× |
| power-12 | 0.031 | 0.031 | 0.082 | 2.66× |
| parameter-solve-4 | 0.434 | 0.331 | 0.085 | 0.26× |
| coefficient-tensors | 1.671 | 0.295 | 0.255 | 0.86× |
| lattice-16x20 | 0.157 | 0.186 | 0.472 | 2.54× |
| reusable-apply-32x4 | 0.232 | 0.233 | 6.046 | 25.91× |

The targeted coefficient-tensor median fell from 1.671 to 0.295 ms (about 5.7×),
with a current Mathematica median of 0.255 ms. The parameter solve fell from 0.434
to 0.331 ms, while multiplication changed only modestly (0.336 to 0.309 ms).
All three remain slower than Mathematica in this run. Other rows are retained,
including regressions relative to the earlier session; no rows were cherry-picked.

## Larger matrices

All inputs are exact and frozen with seed 20261027. Last column retains the earlier
pair of measurements for transparency; it is not used to select a best-case speedup.

| Task | Current WS ms | Current MMA ms | MMA / WS | Earlier WS / MMA ms |
|---|---:|---:|---:|---:|
| dot-128 | 3.838 | 0.477 | 0.12× | 2.282 / 0.286 |
| dot-256 | 17.526 | 2.139 | 0.12× | 10.780 / 1.054 |
| dot-512 | 116.007 | 7.048 | 0.06× | 61.366 / 4.571 |
| solve-128x1 | 7.255 | 9.461 | 1.30× | 4.591 / 6.796 |
| solve-256x4 | 73.097 | 115.182 | 1.58× | 51.973 / 89.626 |
| rank-512x640 | 20.512 | 33.685 | 1.64× | 14.464 / 19.945 |
| null-128x160 | 78.405 | 338.322 | 4.32× | 63.407 / 63.147 |
| rref-128x160 | 83.790 | 215.471 | 2.57× | 63.577 / 68.930 |
| det-256 | 23.036 | 54.101 | 2.35× | 17.197 / 32.104 |
| sparse-tridiagonal-1024 | 44.285 | 508.838 | 11.49× | 36.039 / 286.112 |
| sparse-tridiagonal-4096 | 164.470 | 19445.801 | 118.23× | 135.820 / 15677.437 |

The 1024×1024 sparse tridiagonal system has a random integer RHS. The 4096×4096
case has a manufactured bounded integer solution, which makes rational
reconstruction easier; its large ratio must not be generalized to arbitrary
4096×4096 rational systems. Dense inputs use seeded diagonally dominant integer
matrices. These are authored matrix primitives, not complete downloaded notebook
replays or all matrix distributions relevant to physics.

Large product/determinant/solve/RREF outputs are compared through SHA-256 of **all**
canonical exact scalar strings, including their count, outside timing. This is a
compact cross-system equality check, not a sampled fingerprint. Solves additionally
have exact residual checks; RREF has its pivot/free-column check; nullspaces have
residual, nullity and basis-rank checks (basis normalization may differ).

## Implementation changes

- Batch coefficient-tensor extraction in C++ eliminates per-coefficient Python
  symbol scans, repeated expansion and repeated sparse validation. Bounded polynomial
  batches share a FLINT polynomial space/converter; general function-valued and
  rational parameter coefficients retain the established extraction path. Shape,
  degree, context, sparsity and immutability checks remain enforced.
- Exact elimination exposes its already computed nonzero-pivot certificate, so
  small symbolic solves do not repeat elimination just to obtain conditions.
  Interpolation/modular paths retain a separate certificate when required.
- Condition answers are computed once per result. Conservative interval addition
  stops once a term has no real enclosure. Rational-field preparation avoids
  branch-refinement traversal that cannot change its admitted integer-power expressions;
  parameter specialization and source-domain checks remain.
- Native matrix input packing avoids temporary Python ownership and Expr copies;
  output lists allocate their final size once. An explicitly integral FLINT product
  alternative was tried and removed after it failed to improve the small product.
- Dense rational native operations now permit **1,100,000 list slots per matrix**
  and **1,100,000,000 multiply-adds per product**. These are separate bounds:
  explicit `SparseArray.normal()` still defaults to 100,000 slots, and generic
  sparse/symbolic contraction retains its 200,000-entry/2,000,000-operation limits.
  Sparse matrices are not silently densified.

New tests cross the old native limits, check exact products with large integers
and fractional fallback, reconstruct polynomial/parameter/Gaussian coefficient
tensors, exercise degree cancellation and rejection boundaries, and retain generic
pivot conditions under specialization. The final matrix/linear/assumption/domain/
bridge/compatibility/physics/script run passed **246 tests in 22.47 s**. All 13 matrix
reference pages regenerated with zero failing examples.

## WolfNum at larger sizes

This is a standalone C++ **integer-buffer** comparison, not a Python API comparison.
Both paths include allocation, input packing, computation and integer output
conversion. GPU timings also include synchronization and transfers. CPU FLINT uses
four threads; WolfNum uses its default host-thread policy. Each exact output was
checked, GPU placement was checked, and host fallback was zero. Nine warm calls
per backend are recorded. The CPU-contention qualification applies here too.

| Matrix order | WolfNum GPU ms | FLINT integer buffers ms | First GPU product ms | GPU outputs |
|---|---:|---:|---:|---:|
| 48 | 0.896 | 0.057 | 17.2 | 2304 |
| 128 | 0.764 | 0.403 | 17.5 | 16384 |
| 256 | 2.055 | 2.362 | 19.0 | 65536 |
| 512 | 5.491 | 16.373 | 23.2 | 262144 |

At 512×512, the observed GPU/CPU buffer times are 5.49/16.37 ms. At 48×48 the GPU
is still much slower. The 256 case is near a crossover and does not establish a
robust dispatch threshold. Integer bounds ensure the exact product fits within the
64-bit significand; the probe is not an arbitrary rational solver.

**GPU dispatch is not integrated or enabled.** These figures exclude Python Expr
materialization, which is included in the public WolfSymb matrix timings. Keeping
packed/residue data resident across a sequence of products is the next meaningful
experiment. The [research shortlist](linear-algebra-research-2026-10-26.md) connects
this finding to recent work and distinguishes proposed experiments from shipped changes.

## Reproduction and artifacts

Hardware/kernel/first-call/warm-batch protocol follows the
[initial report](physics-stage3-performance.md). Inputs/setup, correctness checks
and serialization hashes are outside the timed public calls. Each case records five
warm batches with at most 100 calls per batch; long calls use single-call batches.
Worker timeouts are 300 s; Mathematica cases are bounded to 180 s.

```sh
uv run --no-sync python tests/benchmarks/physics_stage3_scale.py run --suite small
uv run --no-sync python tests/benchmarks/physics_stage3_scale.py run
```

Through Wolfbook, read the benchmark notebook and evaluate `physics_stage3_followup.wl`
and `physics_stage3_scale.wl` in its private benchmark kernel. Then:

```sh
uv run --no-sync python tests/benchmarks/physics_stage3_scale.py compare --suite small
uv run --no-sync python tests/benchmarks/physics_stage3_scale.py compare
```

Comparison success means mathematical checks passed, not that every case is faster.
The original input/result files are preserved. New data:

- [Frozen large inputs](../../tests/benchmarks/physics_stage3_scale_inputs.json).
- [Current small WS](../../tests/benchmarks/physics_stage3_followup_after.json),
  [small Mathematica](../../tests/benchmarks/physics_stage3_followup_mathematica.json),
  [small comparison](../../tests/benchmarks/physics_stage3_followup_comparison.json).
- [Current large WS](../../tests/benchmarks/physics_stage3_scale_after.json),
  [large Mathematica](../../tests/benchmarks/physics_stage3_scale_mathematica.json),
  [large comparison](../../tests/benchmarks/physics_stage3_scale_comparison.json).
- [Earlier large WS](../../tests/benchmarks/physics_stage3_scale_firstpass.json),
  [earlier large Mathematica](../../tests/benchmarks/physics_stage3_scale_mathematica_firstpass.json).
- [GPU/CPU buffer probe](../../tests/benchmarks/physics_stage3_scale_wolfnum.json),
  [probe source](../../tests/benchmarks/physics_stage3_wolfnum.cpp).

The optional CPU comparison in the GPU probe is enabled with
`-DWOLFSYMB_PROBE_FLINT`, FLINT headers/library paths, and `-lflint`, in addition to
the WolfNum/Metal build command in the first report. Feed matrix order and flattened
A/B integer entries from the frozen product cases on stdin. Engine initialization,
first-call costs, all warm samples, archive hash and source hash are in the probe JSON.

Final extension SHA-256: `81c9390f1cc75efd8ff728f78bd4588fb6aa7548bf3e2a3b524f45b6576d3139`.
Large input SHA-256: `eafca344dc055d392447cdaeeff4b80029ef9c124498cf4ff06679b924a2be3b`.
Per-source and runner hashes are in both current WS result files and were checked
against the implementation after the run. Unrelated workspace changes were preserved.
