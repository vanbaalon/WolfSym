# N5e: guarded native Radau tableaux and bounded reuse

28 October 2026. Baseline: N5d `207f38d`. This packet moves integrated Lagrange
basis and collocation-matrix construction into C++/FLINT and reuses completed
tableaux across solves. Gauss–Jacobi node generation remains mpmath/Python.
The public solver API, adaptive control, dense accuracy checks and limits remain.

## Research decision

Recent adaptive Radau work motivates preparation reuse; this delivery does not
implement adaptive order or an embedded estimator. The stronger stage-parallel
low-rank correction method is a separate prototype candidate, not a delivered
solver. The [research register](physics-next-round-literature.md#n5e-recent-radau-review-28-october-2026)
records primary sources, adoption status and qualification gates; the
[credit ledger](numerical-methods-credits.md#n5e-guarded-radau-tableaux-28-october-2026)
records authors and dependencies. No upstream implementation source was copied,
newly vendored or installed.

## Arithmetic and reuse contract

- Native construction forms one nodal polynomial, divides it synthetically by
  each linear node factor, then integrates the resulting Lagrange basis. Basis
  construction takes O(s²) arithmetic operations rather than the portable O(s³).
  Matrix evaluation and full moment audits still take O(s³); the entire routine
  is not quadratic. This is an authored implementation of classical polynomial
  arithmetic, not a new collocation method.
- For 3..41 ordered finite nodes ending at exactly one, the private native entry
  accepts 54..4000 context bits with bits > 4s+32. It works at bits+4s+64, rounds
  basis coefficients to the requested bits, evaluates that represented basis
  with guarded Horner arithmetic, and rounds the matrix to the requested bits.
  This intentionally changes tableau rounding from N5d; there is no bitwise
  equivalence claim for old versus new tableaux.
- Every collocation moment through degree s−1 and endpoint quadrature moments
  through degree 2s−2 must meet an absolute residual gate 2^(8−bits) 10^s. This
  is a numerical sanity gate, not a certified enclosure. Independent tests use
  higher-precision construction at the same represented nodes, all moments and
  positive quadrature weights. Rejected native construction uses the original
  portable Lagrange implementation and its original row-sum gate.
- Only nearest-rounding, supported-size/precision tableaux enter the existing
  thread-local prepared-object cache (shared budget 8 MiB, at most 32 entries).
  Keys include bit precision, stage count and native function identity. Values
  contain immutable tuples of plain integers, not mpmath contexts or solutions.
  Hits create fresh caller-context objects and lists; caller mutation cannot
  corrupt future solves. Oversized entries bypass the cache; ordinary eviction
  and clear_caches apply. A successfully computed portable fallback may be cached;
  interrupted or failed computations are not admitted.
- Diagnostics expose tableau_backend and tableau_cache_hit. Abort/deadline checks
  run before lookup, after restoration and at native node/moment boundaries.
  Older extensions retain the portable builder and bounded reuse. Native support
  uses the existing CPython 3.13+ / little-endian 64-bit build boundary.

## Measured preparation and full-output cost

Reproducers: [Python driver](../../tests/benchmarks/physics_n5e_radau.py),
[Python receipt](../../tests/benchmarks/physics_n5e_results.json),
[Wolfram driver](../../tests/benchmarks/physics_n5e_radau.wl) and
[Wolfram receipt](../../tests/benchmarks/physics_n5e_mathematica_qualified.json).
Raw files live under `tests/benchmarks`. Source and native binary hashes are
retained in the receipts.

The parent loads frozen N5d Radau code with the same native build. Each case has
one warm-up and three timed runs in its own sequential subprocess, capped at
60 seconds and 512 MiB RSS. Cold clears only tableau entries before each run;
warm retains them. Other preparation caches and libraries can already be warm.
Requested digits d use d+max(25,s+12) arithmetic digits. Independent accuracy
oracles run outside timing. All 36 cases passed; peak process RSS was 158.05 MiB.
Wall-time medians follow; small differences and non-monotonic cold/warm values
reflect run variability and are not claimed as universal improvements.

| Preparation: digits / stages | N5d ms | N5e cold ms | N5e warm ms |
|---|---:|---:|---:|
| 30 / 3 | 0.253500 | 0.207708 | 0.013417 |
| 30 / 9 | 5.104625 | 3.558083 | 0.050708 |
| 30 / 17 | 45.569000 | 16.268417 | 0.133208 |
| 50 / 17 | 32.553709 | 20.240291 | 0.135709 |
| 100 / 33 | 250.328000 | 125.517958 | 0.540250 |
| 200 / 41 | 828.206375 | 292.969708 | 0.822750 |

The full-output cases include symbolic system preparation, the complete solve
and 64 public full-state queries for y₀′=−20y₀, yᵢ′=−20yᵢ+yᵢ₋₁, yᵢ(0)=1.
The interval is [0,1/20], except the 200-digit case uses [0,10⁻⁶]. Each component
is compared with exp(−20t) times the corresponding partial exponential series;
maximum absolute error must be below 10^(−d+6). Solver tolerances are 10^(−d+8).
This is a preparation-sensitive controlled family, not broad stiff-problem coverage.

| Full solve: states / digits / stages | N5d s | N5e cold s | N5e warm s |
|---|---:|---:|---:|
| 2 / 30 / 9 | 0.044282 | 0.049156 | 0.045546 |
| 4 / 30 / 17 | 0.163998 | 0.155699 | 0.108480 |
| 8 / 30 / 17 | 0.434684 | 0.326322 | 0.355672 |
| 2 / 50 / 17 | 0.095217 | 0.076729 | 0.054996 |
| 2 / 100 / 33 | 1.104412 | 0.492195 | 0.546349 |
| 2 / 200 / 41 | 1.050269 | 0.359217 | 0.295143 |

Cold preparation improves 1.22–2.83×; cached restoration removes most repeated
preparation cost (19–1007× against uncached parent preparation, not full solves).
Cold full-output runs range from 0.90× to 2.92× the parent speed; the smallest
case regressed about 11%. Warm full-output speed ranges from 0.97× to 3.56×.
The 100-digit warm run is slower than its cold run, so no general cold-versus-warm
whole-solve speedup is asserted from this short timing sample.

## Fresh Mathematica comparison

Mathematica 15.0.1 ran through the already-open Wolfbook kernel, without a new
kernel. Each run was capped at 15 seconds and 512 MiB additional memory, with one
warm-up and three measurements after a successful warm-up. It uses the same
precision, domain and 64 full-state outputs. Goals d−4 qualify accuracy against
the same 10^(−d+6) analytic gate; matching tolerance names alone is insufficient.

| States / digits / stages | Automatic s | Stiff extrapolation s |
|---|---:|---:|
| 2 / 30 / 9 | 0.011552 | 0.051143 |
| 4 / 30 / 17 | 0.014844 | 0.090378 |
| 8 / 30 / 17 | 0.040438 | 0.158976 |
| 2 / 50 / 17 | failed | 0.343394 |
| 2 / 100 / 33 | failed | 15 s limit |
| 2 / 200 / 41 | failed | 15 s limit |

Automatic remains faster on the accepted 30-digit cases. At 50 digits, N5e is
4.48× faster cold and 6.24× warm than the accepted extrapolation control.
Failed/limited references remain in the receipt and supply no speed ratio.
The recorded Automatic failures returned $Failed without a retained message tag;
this receipt does not diagnose their cause or claim Mathematica cannot solve them.
Wolfbook and Mathematica remain separate, unbundled tools.

## Verification and remaining work

The targeted native/tableau/Radau checks pass (94 tests). The broader sequential
[regression receipt](../../tests/benchmarks/physics_n5e_validation.json) records
369 passing tests with peak observed RSS below 173 MiB. It covers tableau, stage,
LU, ODE, events, formulations,
sensitivities, dense/Taylor kernels, observables, acceleration, BVP and continuation.
New tests cover 30/50/100/200-digit requests, 3..41 stages, 1195-digit transport,
malformed nodes, native rejection, old extensions, cancellation, cross-context
reuse without context retention, eviction, byte budget and thread locality.

The release extension was built outside Dropbox with two compiler workers.
The shared runtime binary is deliberately left untouched while other native work
is present; rebuild the extension to enable the native builder there. Portable
fallback and tableau reuse remain available with an older extension.

Next: profile and migrate bounded real RHS/Jacobian expression execution, then
one complete Newton trial, retaining callbacks and portable fallbacks. Prototype
stage transformations or low-rank Sylvester corrections separately with original
matrix residuals, conditioning, nonlinear controls and memory-bounded sparse PDE
fixtures before lifting the 256-row coupled-system limit. Adaptive order and
embedded estimators require dense-output error qualification; endpoint order
2s−1 alone cannot replace the current sampled dense checks.


## Follow-up

[N5f](physics-n5f-native-expressions.md) adds bounded native ordered RHS evaluation
and batched state-only Jacobians. Small/affine RHS expressions remain portable
under conservative automatic dispatch. This narrows the Python boundary but
leaves the larger native factor-preparation cost for a structured-stage study.
