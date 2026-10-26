# Dot scaling, compact exact matrices and polynomial solves

**Later follow-up:** [ordinary-expression construction](physics-stage3-normal-performance.md)
improves forced-list output and compares against explicitly unpacked Mathematica
results. The measurements below are preserved as the earlier compact-storage checkpoint.

26 October 2026. **31/31 full-result Mathematica comparisons pass, and 279 regression
tests pass.** The default one-shot product now uses compact storage for eligible
rank-two rational results with **256 or more entries**. Smaller outputs remain
ordinary lists. `normal(result)` materializes lists, and `compact=False` forces
the previous list return contract. This is an intentional API change authorized
for large results. Values are fully computed, not unevaluated multiplication trees.

## Final measured results

Warm medians in milliseconds. **Automatic** includes packing ordinary Expr inputs
on every call; **Resident** starts with explicitly packed inputs. Both compute a
fresh exact product each time. **Forced lists** includes full Expr materialization.
The parameter solve retains its ordinary list/report interface.

| Case | Automatic WS ms | Mathematica ms | MMA / automatic WS | Resident WS ms | Forced lists WS ms |
|---|---:|---:|---:|---:|---:|
| dot-48 | 0.0320 | 0.0599 | 1.87× | 0.0047 | 0.5053 |
| parameter-solve-4 | 0.0459 | 0.1079 | 2.35× | — | 0.0459 |
| dot-128 | 0.3129 | 1.2721 | 4.07× | 0.0701 | 4.1743 |
| dot-256 | 1.1297 | 4.8809 | 4.32× | 0.3367 | 20.5519 |
| dot-512 | 5.6560 | 12.8763 | 2.28× | 2.2094 | 128.9769 |
| dot-1024 | 37.1812 | 68.0465 | 1.83× | 26.7178 | 611.8875 |
| dot-128-40bit | 2.1456 | 8.5672 | 3.99× | 1.3120 | 6.2012 |
| dot-256-40bit | 8.9449 | 59.3065 | 6.63× | 6.1210 | 30.1905 |
| dot-32-170bit | 0.5560 | 0.5583 | 1.00× | 0.5927 | 0.8499 |
| dot-32-rational | 0.1341 | 1.1534 | 8.60× | 0.1056 | 0.3066 |
| chain-128 | 0.4399 | 1.5750 | 3.58× | 0.1094 | 10.7654 |

The targeted default dot cases and parameter solve have lower observed medians
than Mathematica in this run. The 170-bit fallback is effectively at parity, and
its resident median is slightly slower; this is not a robust win. Forcing all
large integer outputs back to Expr lists remains substantially slower.

**Load qualification:** unrelated processes consumed many CPU cores throughout.
They were left untouched. Mathematica was rerun after the final WolfSymb run; its
large-matrix medians also worsened materially from its first pass. These are
shared-machine observations, not controlled claims of universal superiority.
In particular, the final 1024 automatic time exceeds the *earlier* Mathematica
median. FLINT uses four threads; Accelerate and Mathematica retain their respective
default thread policies. The [environment record](../../tests/benchmarks/physics_stage3_dot_environment.json)
and all first-pass files are retained. The broader roadmap's all-workloads-faster
goal remains open.

## Why dot scaled badly

The previous interface packed inputs into FLINT on every call and created an
interned expression plus a Python wrapper for every result entry. That output cost
was larger than arithmetic, and grew badly as the expression table and allocation
traffic grew. Changing only the multiplication kernel could not fix it.

The final forced-list phase probe separates the costs (milliseconds, median of
five calls; output values are retained only long enough for each phase probe):

| Case | Input packing | Arithmetic and native output allocation | Expr materialization |
|---|---:|---:|---:|
| dot-48 | 0.059 | 0.022 | 0.260 |
| dot-128 | 0.368 | 0.174 | 2.100 |
| dot-256 | 1.432 | 0.786 | 14.676 |
| dot-512 | 7.296 | 4.178 | 80.107 |
| dot-1024 | 28.987 | 35.837 | 436.845 |
| dot-128-40bit | 0.400 | 1.163 | 4.208 |
| dot-256-40bit | 1.547 | 6.950 | 21.176 |
| dot-32-170bit | 0.037 | 0.454 | 0.143 |
| dot-32-rational | 0.030 | 0.081 | 0.116 |

The compact representation owns dense exact storage with shape and context once
per matrix. Bounded integers live in contiguous binary64 storage **as exact
integers**; arbitrary integers and rational entries use FLINT rational storage.
No per-entry Expr nodes are constructed until requested. Indexing an entry or row
materializes only that selection. The Mathematica text bridge materializes at the
serialization boundary, so these timings do not claim faster full text export.

## Choosing the automatic threshold

[The size sweep](../../tests/benchmarks/physics_stage3_dot_threshold.json) tests
2, 4, 8, 12, 16, 24, 32, 48, 64, 96 and 128 square matrices, with seven batches of
30 calls per representation. Both input packing and computation are timed.
Compact output already wins at sizes below 16×16; **256 output entries** is a
conservative display threshold that preserves small readable results while being
well beyond the measured performance crossover. It is not a universal optimum for
all shapes, bit lengths, machines or downstream scalar workloads.

```python
from wolfsymb import matrix_dot, packed_matrix, normal

C = matrix_dot(A, B)          # compact automatically at >=256 eligible entries
entry = C[0, 0]              # for PackedMatrix, materialize just one entry
rows = normal(C)             # ordinary nested Expr lists
rows = matrix_dot(A, B, compact=False)  # explicit old return contract

P, Q = packed_matrix(A), packed_matrix(B)
R = matrix_dot(matrix_dot(P, Q), P)     # intermediates remain native
```

Python exposes `PackedMatrix`, `packed_matrix`, `normal` and the `compact` option.
Scripts expose `packedMatrix`, automatic `dot`, `normal`, `dimensions` and `part`.
Packed matrices reject unsupported symbolic/Gaussian/approximate entries;
automatic dispatch retains the existing symbolic and sparse path. Matrix-vector
results remain lists. Other matrix adapters can materialize when necessary;
this is not yet a general compressed symbolic-expression representation.

## Implemented algorithms and literature connection

- **Precision-dependent exact GEMM.** Accelerate is used only when
  `k*maxAbs(A)*maxAbs(B) <= 2^52`. Integer operands, products and every partial sum
  are then exactly representable under conventional GEMM multiply/add or FMA
  arithmetic, independent of blocking order. No approximate rational coercion or
  tolerance-based acceptance occurs. Failed range tests use a residue path or FLINT.
  Shape/bit-length dispatch follows the engineering direction of
  [2026 integer AMX/IFMA work](https://www.texmacs.org/joris/amx/amx.html), not its
  Intel-specific instruction implementation.
- **Fixed-prime residue products and deterministic CRT.** Up to eight distinct
  16-bit primes are compiled into reduction kernels. Residue products satisfy the
  integer-exact GEMM bound; CRT modulus selection exceeds twice a conservative
  signed result bound, proving unique reconstruction. Inputs must have at most
  60 bits and the conservative signed result bound at most 120 bits; otherwise
  FLINT handles the product. Prime specialization is inspired by
  [FiniteFieldSolve](https://arxiv.org/abs/2311.01671). This implements the idea for
  matrix products, not that paper's complete linear solver.
- **Reusable residue planes.** Immutable inputs initialize their residue planes
  once, with thread synchronization, and reuse them across products. Results are
  never memoized. This applies the convert-once workspace idea emphasized by
  [Ozaki 2.5](https://arxiv.org/abs/2609.09095), whose NVIDIA speed predictions are
  model projections rather than measurements. Our implementation and timings are
  CPU/Accelerate; no WolfNum GPU dispatch is enabled.
- **Small polynomial solves.** A direct univariate integer-polynomial path uses
  FLINT fraction-free elimination for square systems of order <=16 and input
  degree <=32, sharing factorization across RHS columns. It avoids constructing
  artificial unknowns, equations, sparse adapters and repeated rational-function
  conversions. A determinant condition protects the generic solution. Nonconstant
  polynomials in an unconstrained complex symbol remain explicitly undecided
  without repeated interval analysis. Active assumptions, singular cases,
  rational-function coefficients and other domains keep the general solver.
  Fraction-free elimination is established, not claimed as a recent invention.

The [research shortlist](linear-algebra-research-2026-10-26.md) still distinguishes
future sparse-ordering/Krylov/specialized-solver experiments from these shipped paths.

## Setup and conversion costs

Milliseconds. Resident first calls include any initial residue-plane preparation;
packing setup creates both operands. `Resident + normal` charges result expansion.

| Case | Pack both inputs | Automatic first call | Resident first call | Resident product + normal, warm | Backend |
|---|---:|---:|---:|---:|---|
| dot-48 | 0.031 | 0.048 | 0.008 | 0.402 | bounded_integer_gemm |
| dot-128 | 0.181 | 0.261 | 0.059 | 3.168 | bounded_integer_gemm |
| dot-256 | 0.651 | 1.114 | 0.343 | 17.424 | bounded_integer_gemm |
| dot-512 | 3.067 | 4.975 | 1.512 | 102.863 | bounded_integer_gemm |
| dot-1024 | 12.616 | 38.698 | 31.301 | 587.011 | bounded_integer_gemm |
| dot-128-40bit | 0.179 | 4.771 | 1.210 | 6.457 | fixed_prime_crt_gemm |
| dot-256-40bit | 0.645 | 9.174 | 5.211 | 31.458 | fixed_prime_crt_gemm |
| dot-32-170bit | 0.046 | 1.128 | 0.275 | 0.747 | flint_rational |
| dot-32-rational | 0.040 | 0.126 | 0.107 | 0.319 | flint_rational |
| chain-128 | 0.193 | 0.422 | 0.073 | 3.446 | bounded_integer_gemm |

## Validation and reproduction

The eleven frozen workloads include 48–1024 dense integer products, 128/256
products with 40-bit entries, arbitrary 170-bit and rational fallbacks, a two-product
chain and the original parameter-solve-4. Input conversion is outside ordinary
operation timing; automatic native packing is inside. Five calibrated warm batches
and first calls are recorded. Full output hashes include every canonical scalar and
the scalar count; symbolic solves additionally have exact residual checks. There
are 11 forced-list, 10 automatic compact and 10 explicitly resident comparisons.

The 279 passing regression tests include independent Python integer/Fraction
products, 24–170-bit inputs, cancellation, boundary ranges, negative values,
rectangular products, concurrent residue reuse, immutability, source domains,
singular specializations, automatic-threshold behavior and bridge serialization.
Fifteen reference pages/examples were regenerated with no failing examples.

```sh
uv pip install -e . --no-deps
uv run --no-sync python tests/benchmarks/physics_stage3_dot_threshold.py
uv run --no-sync python tests/benchmarks/physics_stage3_dot.py run
# Through Wolfbook: evaluate tests/benchmarks/physics_stage3_dot.wl
uv run --no-sync python tests/benchmarks/physics_stage3_dot.py compare
```

Raw artifacts: [frozen inputs](../../tests/benchmarks/physics_stage3_dot_inputs.json),
[WolfSymb timings and source hashes](../../tests/benchmarks/physics_stage3_dot_after.json),
[Mathematica timings](../../tests/benchmarks/physics_stage3_dot_mathematica.json),
[comparison](../../tests/benchmarks/physics_stage3_dot_comparison.json),
[first explicit-storage pass](../../tests/benchmarks/physics_stage3_dot_after_explicit_firstpass.json),
[first automatic-storage pass](../../tests/benchmarks/physics_stage3_dot_auto_firstpass.json),
[first Mathematica pass](../../tests/benchmarks/physics_stage3_dot_mathematica_firstpass.json).

