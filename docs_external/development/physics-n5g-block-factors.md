# N5g: guarded native block triangular factors

28 October 2026. Numerical baseline: N5f; worktree base `09a1e90` also contains
unrelated committed simplifier work. This packet decomposes the represented
Radau iteration matrix into exact dependency blocks and factors them in native
C++/FLINT. The global inverse/conditioning gate and original-matrix correction
residual remain. The public API and 256-row coupled-system limit do not change.

## Structural method and limits

The implementation uses Tarjan's strongly connected components algorithm on the
exact nonzero graph of the assembled matrix. Simultaneous row/column permutation
orders dependency components first; each diagonal block gets pivoted native LU.
Block forward substitution handles the off-diagonal dependencies. This is an
authored classical reduction, not the 2026 low-rank stage method. Primary credits:
[Tarjan (1972)](https://doi.org/10.1137/0201010) and Timothy A. Davis's
[SuiteSparse BTF](https://github.com/DrTimothyAldenDavis/SuiteSparse/tree/dev/BTF)
as a structural design reference. No BTF source is copied, library installed or
maximum-transversal algorithm implemented. The permutation is simultaneous,
not an independently matched row/column permutation or general sparse solver.

- Discover blocks from represented entries, with no tolerance-based zero removal.
  Stage-dependent Jacobians use the same actual assembled matrix. Graph traversal
  is bounded by 256 vertices; extracting its graph still scans the dense matrix.
- Automatically use blocks only for at least 32 rows, at least three components,
  and largest component no larger than half the rows. Two-block systems were
  inconsistent in whole-solve measurements and retain dense LU. This is a
  conservative dispatch rule, not a proof of optimal performance for every input.
- The existing dense storage check allows five n×n nfloat arrays within 64 MiB.
  Structured dispatch additionally requires an eight-array allowance for owned
  blocks and simultaneous multi-RHS scratch; otherwise retain dense LU. Original
  matrix storage remains dense. This packet does not raise matrix or precision
  limits or introduce an unbounded sparse/matrix-free allocation.
- Retain the complete original matrix, diagonal blocks/factors and nonzero
  dependency blocks. The large dense LU buffer is released after block selection.
  Factor reuse still obeys the existing four-entry exact matrix/precision cache.
- Construct the complete approximate inverse using the block solve. Columns from
  later dependency components are structurally zero; skip their arithmetic during
  inverse construction and its matrix product, explicitly initializing them to
  zero. Dependency order is checked before this shortcut. The full I−M R norm,
  full matrix/inverse norms and conditioning threshold are still checked, rather
  than judging only individual diagonal blocks.
- Every returned correction is rounded to the caller's bits and checked against
  the original represented matrix by the existing full residual product. Ninety-six
  working guard bits and the original acceptance thresholds remain. Different
  factorization order can change intermediate rounding; there is no general
  bitwise-equivalence claim for arbitrary factors. These checks are approximate,
  not verified enclosures or global ODE accuracy certificates.
- Cancellation is checked during graph traversal, block preparation, gathers and
  solves. Scratch is local to each solve; owned factors remain reusable after
  rejection/abort. Native arithmetic/conditioning failure retains the portable
  fallback from the original immutable matrix inputs.

Diagnostics add native_block_factorizations, max_native_blocks and
max_native_block_size. The first counts logical factors using multiple blocks;
the other two are maxima over those factors, not current matrix dimensions.
Existing native_factorizations and factor reuse counters keep their meaning.
Older extensions without block metadata continue to work.

## Accuracy-qualified benchmarks

[Main driver](../../tests/benchmarks/physics_n5g_blocks.py),
[raw receipt](../../tests/benchmarks/physics_n5g_results.json),
[interleaved factor receipt](../../tests/benchmarks/physics_n5g_paired.json),
[interleaved full-solve driver](../../tests/benchmarks/physics_n5g_full_pairs.py) and
[full-solve receipt](../../tests/benchmarks/physics_n5g_full_pairs.json) retain
provenance, sources/binary hashes and individual measurements. The baseline uses
frozen N5f Radau Python code and the original dense native factor path, compiled
with the same native extension. The main driver runs independent subprocesses
sequentially, with 60-second / 512-MiB RSS limits, one warm-up and three repetitions.
BLAS/OpenMP environment limits are one thread; FLINT uses its default eight
threads, recorded separately. Matrix kernels may therefore consume more CPU time
than wall time. Parent and new paths have the same thread allowance.

All 32 main cases passed; peak process RSS was 292.77 MiB.
Factor timings include preparation plus eight checked solves; source matrix
assembly and independent higher-precision original-matrix residuals are outside
timing. The reducible family is a lower-bidiagonal Jacobian coupled through a
Radau stage matrix. Dense controls are irreducible, diagonally dominant matrices.
Here digits refer to factor context precision, not an ODE accuracy claim.

| Factor family / rows / digits | Dense ms | Automatic ms | Observed ratio | Selected blocks |
|---|---:|---:|---:|---|
| factor / 34 / 50 | 1.819 | 1.542 | 1.18× | 1 × 34 |
| factor / 136 / 50 | 42.342 | 26.508 | 1.60× | 8 × 17 |
| factor / 256 / 30 | 100.510 | 24.475 | 4.11× | 64 × 4 |
| factor / 246 / 200 | 540.356 | 548.922 | 0.98× | 6 × 41 |
| dense / 32 / 50 | 1.543 | 1.670 | 0.92× | 1 × 32 |
| dense / 128 / 50 | 131.047 | 99.840 | 1.31× | 1 × 128 |
| dense / 256 / 50 | 455.108 | 312.968 | 1.45× | 1 × 256 |

Full solves include symbolic preparation, integration and 64 full-state public
queries, with warmed tableaux. The coupled triangular family, independent
nonlinear control, working precision, analytic oracles and error gates are the
[N5f controls](physics-n5f-native-expressions.md). The 28-state, 9-stage case
adds a 252-row coupled matrix near the unchanged limit. At 200 digits the interval
is [0,10⁻⁶]; other linear cases use [0,1/20]. All full outputs must meet the
independent absolute error gate 10^(−d+6), not merely a solver success flag.

| Full solve: family / states / digits / stages | N5f s | N5g s | Observed ratio |
|---|---:|---:|---:|
| linear / 2 / 30 / 9 | 0.070932 | 0.063001 | 1.13× |
| linear / 4 / 30 / 17 | 0.184202 | 0.193440 | 0.95× |
| linear / 8 / 30 / 17 | 0.757859 | 0.521773 | 1.45× |
| linear / 20 / 30 / 9 | 2.863434 | 1.331071 | 2.15× |
| linear / 28 / 30 / 9 | 5.779391 | 1.590342 | 3.63× |
| linear / 2 / 50 / 17 | 0.129760 | 0.077804 | 1.67× |
| linear / 2 / 100 / 33 | 1.269546 | 1.272402 | 1.00× |
| linear / 2 / 200 / 41 | 0.615280 | 0.554343 | 1.11× |
| nonlinear / 32 / 30 / 17 | 1.443044 | 1.213305 | 1.19× |

All nine full-solve pairs have identical output hashes in this suite. This is
observed fixture agreement, not a promise of bitwise identity on other problems.
The initial two-component experiment and its interleaved follow-ups are retained
as [factor exploration](../../tests/benchmarks/physics_n5g_paired_exploratory.json)
and [full-solve exploration](../../tests/benchmarks/physics_n5g_full_pairs_exploratory.json).
They used a minimum of two components before the final three-component dispatch
rule. Their recorded hashes identify that earlier source/binary state. They are
not timings of the final automatic dispatch. Small-case timings varied with
threading and load; conclusions should not be inferred from one short median.

Final interleaved full solves alternate parent/automatic order, four measurements
after warm-ups in the same process, with FLINT's eight-thread allowance:

| States / digits / stages | N5f s | N5g s | Observed ratio |
|---|---:|---:|---:|
| 2 / 50 / 17 | 0.088199 | 0.083326 | 1.06× |
| 2 / 200 / 41 | 0.489622 | 0.488449 | 1.00× |
| 20 / 30 / 9 | 2.800781 | 1.268343 | 2.21× |

One-block rows run the same dense factor algorithm; their apparent gains or
regressions reflect shared-machine timing variation and detection overhead, not
block-factor improvements. Use the interleaved comparisons for the small cases.
The 20-state paired solve improves 2.21×, while the gated two-state controls remain
near unchanged. The 256-row reducible factor workload improves 4.11× in the main
suite. These are bounded fixture measurements, not universal speed guarantees.

The block path targets reducible systems; dense, nearly irreducible, two-component
and diagonal-per-state controls need not improve. Complete dense inverse storage
and global audits remain, so this is not an asymptotically sparse solver.

## Fresh Mathematica comparison

The [Wolfram driver](../../tests/benchmarks/physics_n5g_radau.wl) and
[qualified receipt](../../tests/benchmarks/physics_n5g_mathematica_qualified.json)
record Mathematica 15.0.1 on the existing Wolfbook kernel. Both systems time
symbolic preparation, integration and the same 64 full-state output queries;
the analytic oracle is outside timing. Mathematica uses working precision
`d + max(25, stages + 12)` and accuracy/precision goals `d − 4`. The stage count
labels the matched WolfSymb case; Mathematica chooses its own discretization.
Every reported passing run meets the same absolute error gate `10^(−d+6)`.
There is one warm-up and three measured runs, each limited to 15 seconds and
512 MiB additional kernel memory. This memory limit differs from the separate
Python process's total-RSS limit. Existing kernel memory is not included.

| States / digits | WolfSymb N5g s | Mathematica Automatic s | Mathematica extrapolation s |
|---|---:|---:|---:|
| 2 / 30 | 0.063001 | 0.010373 | 0.050651 |
| 4 / 30 | 0.193440 | 0.031667 | 0.136059 |
| 8 / 30 | 0.521773 | 0.049953 | 0.278334 |
| 20 / 30 | 1.331071 | 0.168004 | 0.728313 |
| 28 / 30 | 1.590342 | 0.242525 | 1.010335 |
| 2 / 50 | 0.077804 | failed/limited | 0.714024 |
| 2 / 100 | 1.272402 | failed/limited | 15-second limit |
| 2 / 200 | 0.554343 | failed/limited | 15-second limit |

Mathematica remains faster on all tested 30-digit full solves. At 50 digits,
WolfSymb is about 9.2× faster than the qualified linearly implicit Euler
extrapolation run in the main suite (about 8.6× using the interleaved WolfSymb
median). That case uses the unchanged dense factor route, so this is not an
N5g block-factor gain. Automatic returned `$Failed` under the driver's validity
and message checks at 50/100/200 digits; the receipt does not establish why.
Failed or limited runs provide no valid speed ratio, nor evidence that
Mathematica cannot solve those problems with different settings. The comparison
supports further work on full-solver overhead and irreducible stage reductions,
not a blanket claim to outperform Mathematica.

## Verification and next work

The [sequential regression receipt](../../tests/benchmarks/physics_n5g_validation.json)
records 394 passing tests, with peak observed RSS 172.86 MiB.
New checks cover permuted multi-component matrices at 30/50/100/200 digits,
stage-dependent Jacobians, pivoting within blocks, disconnected components,
independent high-precision inverse/condition estimates and repeated RHS residuals.
A tiny nonzero closes a cycle and must merge the components. A matrix with
perfectly conditioned diagonal blocks but huge off-diagonal coupling must still
fail the global gate. Singularity, cancellation/reuse, thread callers, diagnostics
and portable fallback are covered. Existing ODE, events, sensitivity, dense/Taylor,
BVP and continuation checks remain required.

The extension was built outside Dropbox with at most two compiler workers.
The shared runtime binary is left untouched to preserve other native work;
rebuild to enable this factor path there. Older extensions retain dense native
or portable factors. Wolfbook remains separate and unbundled.

Next qualify reductions for irreducible stage systems: the recent adaptive Radau
and low-rank Sylvester-correction literature in the research register remains
relevant there. Original-system residuals, transform conditioning, full dense
accuracy and bounded memory must precede lifting the 256-row limit. Avoid
replacing the global condition audit with per-block diagnostics or a sampled
inverse test merely to obtain a faster benchmark.

## Credits

Tarjan (1972) supplies the SCC algorithm; Timothy A. Davis's SuiteSparse BTF is a
structural reference. FLINT's Fredrik Johansson and contributors supply existing
nfloat LU, matrix products and solves. The graph extraction, block dispatch,
precision-preserving assembly, inverse zero-column handling and global-audit
integration are authored work. No upstream implementation source was copied or
new dependency introduced. Existing FLINT/mpmath/CPython/nanobind credits apply;
see the [credit ledger](numerical-methods-credits.md#n5g-native-block-triangular-factors-28-october-2026).
