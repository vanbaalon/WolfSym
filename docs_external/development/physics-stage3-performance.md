# Stage 3: exact matrix performance against Mathematica

Follow-up: [further optimization, large matrices and updated GPU probes](physics-stage3-scale-performance.md).
The measurements below are the preserved initial comparison.

26 October 2026. **Correctness comparisons: 13/13 pass. Performance goal: still open.**
The final run has lower WolfSymb medians on 9 of 13 tasks. Nullspace is effectively
at parity (0.98×); dense product, the small parameterized solve and coefficient
tensors remain substantially slower. Earlier runs put nullspace slightly ahead;
we do not claim a stable win for it. These are measured matrix primitives on one
machine, not complete downloaded-notebook runtimes or a general Mathematica speed claim.

## Frozen comparison

All times below are warm median milliseconds; **speedup = Mathematica / optimized
WolfSymb**, so greater than one favors WolfSymb. Every row passed its mathematical
checks and the cross-system signature comparison. Before/after improvements and
Mathematica wins are different claims.

| Task | WolfSymb before (ms) | WolfSymb after (ms) | Mathematica (ms) | Speedup |
|---|---:|---:|---:|---:|
| dense-solve-64 | 35.628 | 0.924 | 1.099 | 1.19× |
| multiple-rhs-48x8 | 33.226 | 1.311 | 2.421 | 1.85× |
| sparse-tridiagonal-256 | 8.977 | 4.055 | 13.170 | 3.25× |
| rank-48x64 | 36.828 | 0.103 | 0.170 | 1.64× |
| nullspace-48x64 | 53.299 | 4.018 | 3.923 | 0.98× |
| rref-48x64 | 55.435 | 3.986 | 4.964 | 1.25× |
| determinant-48 | 70.806 | 0.310 | 0.480 | 1.55× |
| dot-48 | 55.850 | 0.336 | 0.042 | 0.12× |
| power-12 | 3.893 | 0.031 | 0.065 | 2.13× |
| parameter-solve-4 | 0.480 | 0.434 | 0.064 | 0.15× |
| coefficient-tensors | 1.489 | 1.671 | 0.187 | 0.11× |
| lattice-16x20 | 0.786 | 0.157 | 0.343 | 2.18× |
| reusable-apply-32x4 | 6.251 | 0.232 | 5.082 | 21.90× |

The largest improvement against our previous implementation is rank (about
356×).
Coefficient tensor construction was not optimized; its small baseline regression
is retained in the table rather than removed. Small differences require repeated
measurements under comparable load. In particular, nullspace changed sides between
runs and remains an open performance case.

Reusable application excludes operator construction on **both** systems.
The final run separately records construction: WolfSymb
5.718 ms, Mathematica
4.764 ms. WolfSymb constructs an exact inverse,
then performs native rational multiplication. This is not a numerical LU object.
Construction plus one warm application is about
5.950 ms versus
9.846 ms in this run;
construction figures are single observations, not repeated medians. The original
baseline did not separately record construction cost.

## What changed

- Dense exact rational matrices pack directly into FLINT once. Solves handle all
  RHS columns together; determinant, RREF, nullspace, inverse, product and integer
  powers no longer build symbolic equations or execute Python scalar loops.
- Rank first clears row denominators and checks rank modulo the prime 2147483647.
  Full rank in that image proves full rank over the rationals. An inconclusive
  image always falls back to exact integer rank, including bad-prime cases.
- Numeric sparse preparation skips per-entry domain analysis, assumption-object
  construction, substitution and refinement. Source-domain restrictions and scoped
  assumptions still appear in the final result or error.
- Dense LLL inputs bypass the sparse conversion and densification round trip.
  Native integer/shape/bit checks and the exact unimodular lattice certificate
  remain in place. Small reusable dense operators construct their inverse directly.
- Symbolic, Gaussian, sparse, rectangular/singular solve and explicit-method cases
  retain the appropriate general paths. Exact float rejection, shape/fill limits,
  custom contexts and interruption checks remain covered. One FLINT call is not
  cooperatively interruptible mid-call.

The baseline profile of the 64×64 solve spent most of its time in adapter
preparation: about 75 ms out of 89 ms under cProfile, including thousands of
repeated domain/refinement checks. Those instrumented figures diagnose the
bottleneck; the table uses uninstrumented wall time. A separate LLL profile showed
its Python sparse round trip dominated the public call.

## Protocol and scope

- Machine: Apple M5 Max, 18 CPU cores, 40 GPU cores, 128 GiB RAM; macOS 26.6.2 ARM64.
- Python: 3.14.6 (main, Jun 10 2026, 10:03:53) [Clang 21.0.0 (clang-2100.0.123.102)]. WolfSymb FLINT thread setting: 4.
- Mathematica: 15.0.1 for Mac OS X ARM (64-bit) (July 2, 2026), live private Wolfbook kernel
  `k-a84e968e` (`physics-stage3-benchmark`). It uses its default thread policy;
  this is a comparison of the recorded configurations, not an equal-core scaling study.
- Inputs: deterministic seed 20261026, exact integers and rational functions,
  frozen in [physics_stage3_inputs.json](../../tests/benchmarks/physics_stage3_inputs.json).
  The 256×256 tridiagonal solve uses sparse storage on both sides. Other numeric
  matrices are dense; the coefficient and parameter cases exercise symbolic paths.
  These fixtures are authored analogues for coefficient matching, exact matrix
  algebra and lattice calculations, not extracted full notebook executions.
- Parsing/importing input data, building Expr inputs, process/kernel startup and
  correctness checks are outside timings. The public operation, result construction
  and dispatch are inside. WolfSymb solve/rank/RREF/nullspace calls request reports;
  their metadata overhead is included. Mathematica returns its usual values.
- Each case records its first timed call separately, then calibrates batches toward
  50 ms with a 100-call cap and records five warm samples. Small operations hit the
  cap before 50 ms. First timed call is not a guarantee of an entirely cold machine
  or kernel. WolfSymb uses a separate worker process per case; Mathematica uses the
  same private live kernel. No independent benchmark jobs run concurrently.
- This measures in-process APIs. JSON transport, W-wrapper service calls and frontend
  rendering are outside the comparison and need their own workflow benchmarks.
- Exact residuals check solves and nullspaces; pivot/free-column reconstruction checks
  RREF; polynomial reconstruction checks coefficient tensors. Determinants/products/
  powers compare exact rational signatures across systems. The parameterized solve
  also has a symbolic residual check; its cross-system signature specializes `g=3`.
  LLL may choose another basis: compare Gram determinants across systems, while
  WolfSymb separately verifies `B=U*A` and `det(U)=±1` natively.

The final Mathematica evaluation completed with no kernel messages. Raw data retain
first-call costs, all samples, repetitions and correctness signatures:
[before](../../tests/benchmarks/physics_stage3_before.json),
[after](../../tests/benchmarks/physics_stage3_after.json),
[Mathematica final](../../tests/benchmarks/physics_stage3_mathematica.json),
[Mathematica initial](../../tests/benchmarks/physics_stage3_mathematica_initial.json),
[comparison](../../tests/benchmarks/physics_stage3_comparison.json).
The initial Mathematica run and initial comparison are retained; the published
comparison uses the final runs, not the fastest observed case from different runs.

## WolfNum GPU assessment

WolfNum is available in the sibling checkout `../2026 WolfNum`; no Python package
is installed. A standalone C++ consumer built successfully against its current
public headers and `build/liblimbforge.a`. Source checkout identifier:
`9e88e9dbcb2ebf2fda1025988ade9cfc0b5f4e0b`. The archive has its own hash below; its build provenance
is not inferred solely from the checkout revision.

The [probe](../../tests/benchmarks/physics_stage3_wolfnum.cpp) runs the **same frozen
48×48 integer product** with `gemm_gpu`, 64-bit significands and no host fallback.
All 2304 outputs were placed on the Apple M5 Max GPU and matched the exact integer
reference. Inputs and exact output bounds fit within the significand, so no
rounding changes these answers. This does not establish an exact rational-solver backend.

Nine warm calls gave a median **0.881 ms**, including host
allocation/packing, upload, GPU work, synchronization, download and integer output
conversion. Engine construction took 32.5 ms;
the first product took 232.4 ms. The warm CPU WolfSymb product
is 0.336 ms, and Mathematica
0.042 ms. GPU timing does
not include Python Expr construction, so adding that layer would not rescue this case.
**GPU dispatch is not enabled for these exact matrix APIs.** Larger batches or resident
numerical workloads in Stages 5–8 remain candidates and must demonstrate end-to-end
benefit and the required accuracy/certification before dispatch is enabled.
[Raw GPU evidence](../../tests/benchmarks/physics_stage3_wolfnum.json).

## Validation and remaining work

- 240 tests passed across matrix/fast-path, linear, assumptions, domain, Mathematica
  bridge/compatibility, physics fixtures and script suites (17.95 s final run).
- All 13 matrix reference pages were regenerated with zero failing examples.
- All 13 frozen cross-system benchmark comparisons passed mathematical checks.
- New tests cover independent Fraction products, Leibniz determinant, inverse/power
  residuals, rank-deficient/bad-prime matrices, multiple RHS, singular fallback,
  source exclusions, approximate-input rejection and context preservation.

The all-cases-faster goal remains **open**. Next performance work should target the
public dense-product representation/boxing costs, symbolic preparation and pivot
certification for small parameter systems, and coefficient-tensor extraction and
construction. Nullspace needs a reproducible margin beyond normal timing variation.
Do not replace exact rationals with floating-point GPU answers to satisfy a timing target.

## Reproduce

From the repository root, with the editable extension installed:

```sh
uv run --no-sync python tests/benchmarks/physics_stage3.py run --output tests/benchmarks/physics_stage3_after.json
```

Open [physics_stage3.wb](../../tests/benchmarks/physics_stage3.wb) through Wolfbook,
read its context, and run the cell that loads `physics_stage3.wl` in the bound
benchmark kernel. This writes the Mathematica JSON. Then:

```sh
uv run --no-sync python tests/benchmarks/physics_stage3.py compare --output tests/benchmarks/physics_stage3_after.json
```

`compare` fails on correctness mismatches; its exit status alone is **not** a
performance pass. Inspect every speedup row. `generate` regenerates the seeded
input file and WL runner; preserve recorded inputs/results before changing the suite.

The optional GPU consumer builds without modifying the WolfNum checkout:

```sh
c++ -std=c++17 -O3 -I'../2026 WolfNum/include' tests/benchmarks/physics_stage3_wolfnum.cpp '../2026 WolfNum/build/liblimbforge.a' -framework Metal -framework Foundation -o /tmp/physics_stage3_wolfnum
```

Feed stdin with `48`, followed by the flattened integer entries of `A` and `B`
from the `dot-48` case in the frozen input JSON. Its stdout is the raw GPU JSON;
exactness or placement failures give a nonzero exit status.

## Artifact identity

- Input SHA-256: `dc608c55b3f3c72e099856d7cf784cb20fe4185b366debc8e5794abc7e0464ea`.
- Benchmark runner SHA-256: `91c51ab27b3f17cf1a074a1439afe4a5ed8daf3b2850d94df18ff9cfdbcf6531`.
- Baseline extension SHA-256: `f3b2d48eb3e38470f2af1751b4669681f4c5e607419debea1ec63dd8f3e959e7`.
- Optimized extension SHA-256: `8eaf3be8677d3d98389717ef6a70a7f3ab12397387d910256c74a7fd99e8734c`.
- WolfNum archive SHA-256: `27e2e170da1ddf3b87b85964d4ad7377a2b1bda17a5768f29982d66e653a329b`.
- Per-source hashes for the matrix adapter, native binding and solver are recorded
  in the optimized raw JSON. Existing unrelated workspace changes were preserved;
  these hashes identify the measured artifacts more precisely than a repository HEAD.
