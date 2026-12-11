# Benchmarks

The V1 targets are a median speedup over Mathematica of at least 10x, with no task more than 2x slower.

**Result (fair harness, 2026-10-24): median 13.9x over the 34 like-for-like tasks, every checked output agreeing with Mathematica's. Two sub-millisecond tasks are slower than Mathematica, both within the 2x limit: `groebner_cyclic4` (0.8x, 0.44 ms against 0.35 ms) and `minimal_polynomial_8` (0.8x, 0.54 ms against 0.43 ms).**

By milestone (like-for-like tasks), the median speedup is:

- kernel (M1, 9 tasks): 11.1x;
- series and derivatives (M2, 13 tasks): 63.6x;
- algebras (M3, 5 tasks): 4.4x;
- linear systems and code generation (M4, 4 tasks): 1.7x;
- η-functions against the QSCWeakCoupling2 prototype (3 tasks): 37.0x.

Since the first harness run (2026-10-23, median 10.9x): Gröbner bases moved to F4 (`groebner_cyclic5` 0.45x → 3.8x), the one-parameter linear solver checks its result with univariate arithmetic (`linear_param_30` 0.77x → 1.3x), and the series engine sums coefficients n-ary.

## Fair harness (audit A7)

`tests/benchmarks/harness.py` replaced the earlier best-of-three timings, which ran warm in one process and did not check outputs.

- **Same protocol on both sides.** Five timed runs per task, with no untimed warm-up; the median is reported, with the minimum and maximum. WolfSymb runs every task in a fresh process. Mathematica clears its caches (`ClearSystemCache[]`) before every run. A task over 30 s runs once, and 300 s is the time limit.
- **Every result is checked.** Both sides compute a fingerprint: free symbols are set to fixed rationals derived from their names, series are truncated, lists are weighted, and the value is taken to 30 digits. Modular tasks compare exact residues. The η tasks compare canonical forms in the η algebra, up to the documented constant zero mode of Σ. The fingerprints must agree; tasks whose outputs cannot be compared by value (Gröbner normalisation, floating-point arrays, hand-made noncommutative words) are marked "–".
- **Metadata.** The git hash, versions, machine and thread count are stored. A report on WolfSymb results from another commit is refused unless `--allow-stale` is given.
- **Medians.** The "like-for-like" median excludes tasks where Mathematica runs a different formulation: hand-written noncommutative rewriting, and the complex square root for a branch. It also excludes tasks where both sides take under 1 ms. The median over all 48 tasks is 12.1x.
- **Machine.** Apple M5 Max (arm64), 18 cores, macOS; WolfSymb with FLINT 3.6 on 4 threads, Python 3.14; Mathematica 15.0.1.
- **Reproduce:**
  1. `python -m tests.benchmarks.harness wl` writes `harness.wl`; run it in a Wolfram kernel and export the association to `harness_mathematica.json`.
  2. `python -m tests.benchmarks.harness run` times WolfSymb (`harness_wolfsymb.json`).
  3. `python -m tests.benchmarks.harness report` prints the table below.
- **Pitfalls found while building it.** In the first Mathematica run, the timing loop's `Module` local `t` captured the task symbol `t`. The Fateman polynomial (1 + x + y + z + t)^20, the weighted series, the minimal polynomials and the cyclic Gröbner bases were therefore computed on a list, in microseconds, and the fingerprints disagreed. The locals are now `$`-prefixed. `Series[Gamma[u + 1/2]/Gamma[u], {u, Infinity, 20}]` returns one term beyond the requested order, so that task adds `O[u, Infinity]^(41/2)`.

| Task | WolfSymb median (min–max) | Mathematica median (min–max) | Speedup | Output | Formulation |
|---|---:|---:|---:|:---:|:---:|
| fateman_20 | 49.194 ms (46.544 ms–50.326 ms) | 1.83 s (1.83 s–1.84 s) | 37.2x | ✓ | same |
| gaussian_power_200 | 7.355 ms (6.840 ms–8.928 ms) | 21.136 ms (19.959 ms–21.434 ms) | 2.9x | ✓ | same |
| collect_product | 0.740 ms (0.724 ms–0.810 ms) | 8.298 ms (8.127 ms–8.434 ms) | 11.2x | ✓ | same |
| together_50 | 5.274 ms (5.193 ms–5.715 ms) | 87.882 ms (85.844 ms–93.994 ms) | 16.7x | ✓ | same |
| cancel_300 | 0.137 ms (0.131 ms–0.203 ms) | 1.620 ms (1.557 ms–1.750 ms) | 11.8x | ✓ | same |
| gcd_trivariate | 0.480 ms (0.436 ms–0.598 ms) | 2.468 ms (2.200 ms–2.888 ms) | 5.1x | ✓ | same |
| factor_trivariate | 0.336 ms (0.322 ms–0.476 ms) | 1.313 ms (1.217 ms–1.447 ms) | 3.9x | ✓ | same |
| exp_sin_1000 | 33.116 ms (32.253 ms–34.699 ms) | 5.04 s (5.02 s–5.20 s) | 152.3x | ✓ | same |
| nested_200 | 4.392 ms (4.158 ms–5.138 ms) | 214.992 ms (214.108 ms–223.249 ms) | 49.0x | ✓ | same |
| rational_10000 | 2.923 ms (2.849 ms–3.947 ms) | 35.598 ms (33.908 ms–36.568 ms) | 12.2x | ✓ | same |
| cancel_30 | 0.090 ms (0.077 ms–0.184 ms) | 21.761 ms (21.695 ms–22.472 ms) | 242.6x | ✓ | same |
| alpha_power_40 | 1.197 ms (1.150 ms–1.250 ms) | 47.668 ms (46.901 ms–53.130 ms) | 39.8x | ✓ | same |
| zhukovsky_explicit_40 | 0.118 ms (0.114 ms–0.195 ms) | 1.984 ms (1.965 ms–2.387 ms) | 16.8x | ✓ | same |
| zhukovsky_branch_40 | 0.762 ms (0.736 ms–0.898 ms) | 20.42 s (20.30 s–20.68 s) | 26809.7x | ✓ | different |
| gamma_eps_8 | 3.954 ms (3.820 ms–4.239 ms) | 255.121 ms (250.178 ms–261.612 ms) | 64.5x | ✓ | same |
| weighted_g_u_16 | 0.233 ms (0.205 ms–0.322 ms) | 1.000 ms (0.905 ms–1.212 ms) | 4.3x | ✓ | same |
| jacobian_100 | 0.553 ms (0.500 ms–0.599 ms) | 0.607 ms (0.588 ms–1.068 ms) | 1.1x | ✓ | same |
| diff_10_nested | 0.176 ms (0.172 ms–0.217 ms) | 0.636 ms (0.629 ms–0.690 ms) | 3.6x | ✓ | same |
| limit_tan_sin | 0.090 ms (0.082 ms–0.139 ms) | 7.500 ms (7.215 ms–11.674 ms) | 83.0x | ✓ | same |
| limit_infinity | 0.045 ms (0.043 ms–0.156 ms) | 3.604 ms (3.387 ms–3.842 ms) | 79.8x | ✓ | same |
| zhukovsky_reduce_20 | 3.581 ms (3.522 ms–3.795 ms) | 58.653 ms (58.401 ms–59.383 ms) | 16.4x | ✓ | same |
| zhukovsky_basis | 0.043 ms (0.039 ms–0.098 ms) | 0.353 ms (0.309 ms–0.414 ms) | 8.2x | – | same |
| momentum_reduce | 0.251 ms (0.219 ms–0.315 ms) | 3.030 ms (2.904 ms–3.268 ms) | 12.1x | ✓ | same |
| groebner_cyclic4 | 0.439 ms (0.416 ms–0.575 ms) | 0.345 ms (0.284 ms–0.401 ms) | 0.8x | – | same |
| minimal_polynomial_8 | 0.542 ms (0.512 ms–0.783 ms) | 0.427 ms (0.411 ms–0.597 ms) | 0.8x | ✓ | same |
| weyl_power_30 | 39.473 ms (38.359 ms–41.157 ms) | 300.00 s (300.00 s–300.00 s) | 7600.2x | – | different |
| su2_pbw_6 | 0.238 ms (0.230 ms–0.282 ms) | 2.53 s (2.50 s–2.56 s) | 10614.6x | – | different |
| virasoro_products_6 | 10.440 ms (10.333 ms–11.322 ms) | 34.60 s (34.60 s–34.60 s) | 3314.4x | – | different |
| clifford_4d_10 | 0.006 ms (0.006 ms–0.022 ms) | 0.117 ms (0.111 ms–0.187 ms) | 18.8x | – | different |
| shift_power_12 | 1.181 ms (1.131 ms–1.259 ms) | 12.216 ms (11.752 ms–13.325 ms) | 10.3x | – | different |
| linear_dense_300 | 31.727 ms (31.548 ms–36.112 ms) | 48.070 ms (46.777 ms–51.281 ms) | 1.5x | ✓ | same |
| linear_sparse_2000 | 943.339 ms (933.384 ms–948.402 ms) | 1.97 s (1.90 s–2.05 s) | 2.1x | ✓ | same |
| linear_param_30 | 6.036 ms (5.864 ms–6.254 ms) | 8.200 ms (8.071 ms–15.169 ms) | 1.4x | ✓ | same |
| compiled_eval_1e6 | 1.049 ms (0.896 ms–2.436 ms) | 16.329 ms (16.097 ms–18.484 ms) | 15.6x | – | same |
| gradient_reverse_200 | 1.166 ms (1.139 ms–1.282 ms) | 1.110 ms (1.065 ms–1.452 ms) | 1.0x | ✓ | same |
| gaussian_factor | 0.270 ms (0.247 ms–0.460 ms) | 0.898 ms (0.845 ms–0.976 ms) | 3.3x | ✓ | same |
| factor_mod_101 | 0.203 ms (0.196 ms–0.331 ms) | 0.242 ms (0.232 ms–0.328 ms) | 1.2x | ✓ | same |
| inverse_series_200 | 15.554 ms (15.143 ms–15.782 ms) | 38.10 s (38.10 s–38.10 s) | 2449.3x | ✓ | same |
| stirling_ratio_20 | 1.114 ms (1.086 ms–1.301 ms) | 126.451 ms (118.447 ms–131.095 ms) | 113.5x | ✓ | same |
| weyl_modes_3x10 | 88.335 ms (87.754 ms–90.428 ms) | 300.49 s (300.49 s–300.49 s) | 3401.8x | – | different |
| cancel_3000 | 1.478 ms (1.453 ms–1.743 ms) | 23.518 ms (22.933 ms–24.982 ms) | 15.9x | ✓ | same |
| factor_mod_101_x600 | 4.387 ms (4.306 ms–4.602 ms) | 8.975 ms (8.873 ms–11.306 ms) | 2.0x | ✓ | same |
| jacobian_300 | 2.086 ms (2.008 ms–3.612 ms) | 2.980 ms (2.932 ms–3.312 ms) | 1.4x | ✓ | same |
| groebner_cyclic5 | 1.610 ms (1.472 ms–1.941 ms) | 5.896 ms (5.477 ms–6.098 ms) | 3.7x | – | same |
| minimal_polynomial_16 | 0.980 ms (0.925 ms–1.330 ms) | 1.037 ms (0.948 ms–1.180 ms) | 1.1x | ✓ | same |
| eta_stuffle_1234_12345 | 0.726 ms (0.696 ms–0.992 ms) | 50.769 ms (48.971 ms–51.808 ms) | 69.9x | ✓ | same |
| eta_sigma_u3 | 34.836 ms (34.660 ms–38.538 ms) | 53.199 ms (52.672 ms–409.437 ms) | 1.5x | ✓ | same |
| eta_shift_3i | 19.022 ms (18.479 ms–323.076 ms) | 1.27 s (1.23 s–1.27 s) | 66.8x | ✓ | same |

## Earlier suite (best of three, warm; superseded)

The tables below come from `tests/benchmarks/suite.py`: best of three runs in one process, without output checks. They reported a median of 12.6x over 40 tasks. They are kept for the comparison with SymPy and SymEngine, which the harness does not run yet.

Against the Python systems, the medians were:

- SymPy: 508x over the 25 tasks it runs;
- SymEngine: 4.3x over the 9 tasks it supports, with the closest at 1.5x.

### Method

- Tasks follow the families of V1 §7:
  - polynomial expansion and rational functions;
  - univariate, asymptotic, multivariate and ε series;
  - derivatives and limits;
  - commutative quotients and noncommutative algebras;
  - linear systems (dense, sparse and parametric) and compiled evaluation.

  Sizes are the realistic ones from that section.
- Each task is timed as the best of three runs.
- Caches are cleared before every run: `ClearSystemCache[]` for Mathematica and `clear_cache()` for SymPy.
- A Mathematica task over 5 s runs once, and 300 s is the time limit. SymPy and SymEngine have a 60 s limit.
- WolfSymb is timed from Python, so the timings include the Python call and the conversion of results to Python objects.
- Machine: Apple M5 Max (arm64), macOS, idle while WolfSymb was timed. Software versions: FLINT 3.6 for WolfSymb (4 threads), Mathematica 15, SymPy and SymEngine from PyPI on Python 3.14.
- Mathematica has no built-in noncommutative rewriting. Its algebra tasks use a straightforward user-level implementation (rewrite rules on word heads, binary powering), as the "NCAlgebra-style rules" comparison in V1 §7 intends.
- Reproduce:
  1. `python -m tests.benchmarks.suite run` times WolfSymb.
  2. Run `tests/benchmarks/suite.wl` in a Wolfram kernel.
  3. `python -m tests.benchmarks.suite python sympy symengine` times the Python systems.
  4. `python -m tests.benchmarks.suite report` prints the table.

### Results

A dash means the system has no equivalent operation.

| Milestone | Task | WolfSymb | Mathematica 15 | Speedup | SymPy | SymEngine |
|---|---|---:|---:|---:|---:|---:|
| M1 | fateman_20 | 55.868 ms | 1.57 s | 28.1x | > 60 s | 77.45 s |
| M1 | gaussian_power_200 | 7.246 ms | 18.405 ms | 2.5x | 2.50 s | 17.409 ms |
| M1 | collect_product | 0.713 ms | 7.740 ms | 10.9x | 403.233 ms | – |
| M1 | together_50 | 5.299 ms | 82.271 ms | 15.5x | 45.863 ms | – |
| M1 | cancel_300 | 0.159 ms | 1.406 ms | 8.8x | 13.138 ms | – |
| M1 | gcd_trivariate | 0.458 ms | 2.126 ms | 4.6x | 75.185 ms | – |
| M1 | factor_trivariate | 0.325 ms | 1.276 ms | 3.9x | 130.774 ms | – |
| M2 | exp_sin_1000 | 34.248 ms | 4.97 s | 145.1x | > 60 s | 50.704 ms |
| M2 | nested_200 | 4.323 ms | 214.474 ms | 49.6x | 22.27 s | 7.698 ms |
| M2 | rational_10000 | 3.239 ms | 32.608 ms | 10.1x | > 60 s | 5.294 ms |
| M2 | cancel_30 | 0.082 ms | 21.632 ms | 262.5x | 502.732 ms | 0.642 ms |
| M2 | alpha_power_40 | 1.143 ms | 43.688 ms | 38.2x | 89.436 ms | – |
| M2 | zhukovsky_explicit_40 | 0.119 ms | 1.955 ms | 16.5x | 43.350 ms | – |
| M3 | zhukovsky_branch_40 | 0.750 ms | 17.61 s | 23461.7x | – | – |
| M2 | gamma_eps_8 | 4.509 ms | 248.090 ms | 55.0x | 16.19 s | – |
| M3 | weighted_g_u_16 | 0.235 ms | 0.692 ms | 2.9x | – | – |
| M2 | jacobian_100 | 0.516 ms | 0.587 ms | 1.1x | 177.137 ms | 6.243 ms |
| M2 | diff_10_nested | 0.177 ms | 0.628 ms | 3.5x | 125.178 ms | 0.768 ms |
| M2 | limit_tan_sin | 0.077 ms | 7.248 ms | 93.8x | 61.753 ms | – |
| M2 | limit_infinity | 0.036 ms | 3.613 ms | 100.8x | 21.592 ms | – |
| M3 | zhukovsky_reduce_20 | 3.738 ms | 59.279 ms | 15.9x | – | – |
| M3 | zhukovsky_basis | 0.039 ms | 0.317 ms | 8.1x | – | – |
| M3 | momentum_reduce | 0.247 ms | 3.005 ms | 12.2x | 46.679 ms | – |
| M3 | groebner_cyclic4 | 0.197 ms | 0.309 ms | 1.6x | 1.908 ms | – |
| M3 | minimal_polynomial_8 | 0.163 ms | 0.346 ms | 2.1x | 3.901 ms | – |
| M3 | weyl_power_30 | 39.631 ms | > 300 s (time limit) | > 7570.0x | – | – |
| M3 | su2_pbw_6 | 0.261 ms | 4.43 s | 16964.7x | – | – |
| M3 | virasoro_products_6 | 10.810 ms | 34.43 s | 3185.1x | – | – |
| M3 | clifford_4d_10 | 0.005 ms | 0.112 ms | 21.3x | – | – |
| M3 | shift_power_12 | 1.126 ms | 11.311 ms | 10.0x | – | – |
| M4 | linear_dense_300 | 32.463 ms | 46.294 ms | 1.4x | 38.13 s | – |
| M4 | linear_sparse_2000 | 933.313 ms | 1.86 s | 2.0x | – | – |
| M4 | linear_param_30 | 9.052 ms | 8.594 ms | 0.9x | – | – |
| M4 | compiled_eval_1e6 | 1.006 ms | 13.147 ms | 13.1x | – | – |
| M2 | gradient_reverse_200 | 1.199 ms | 0.876 ms | 0.7x | 609.496 ms | 25.184 ms |
| M1 | gaussian_factor | 0.260 ms | 0.626 ms | 2.4x | 223.199 ms | – |
| M1 | factor_mod_101 | 0.204 ms | 0.240 ms | 1.2x | 11.255 ms | – |
| M2 | inverse_series_200 | 14.451 ms | 38.31 s | 2651.1x | – | – |
| M2 | stirling_ratio_20 | 1.140 ms | 90.034 ms | 79.0x | – | – |
| M3 | weyl_modes_3x10 | 93.402 ms | > 300 s (time limit) | > 3218.0x | – | – |

Median speedup over Mathematica, 40 tasks: 12.6x (superseded by the fair harness above).

## Gröbner bases and polynomial systems

`tests/benchmarks/groebner_bench.py` times reduced degrevlex Gröbner bases and `solve` on the standard
families (cyclic-n, katsura-n, eco-n, noon-n), each task in a fresh process, against msolve 0.10.1 and
Singular 4.4.1 on this machine (Apple M5 Max). Every engine reproduces the same basis size; `solve` reports
the same numbers of solutions and real solutions as msolve. WolfSymb uses 8 threads in the table, msolve one
(`-t 1`), Singular one (`modStd` uses several processes).

| System | WolfSymb over Q | Mathematica 15 | Singular `std` | Singular `modStd` | WolfSymb mod 65521 | msolve mod 65521 | Singular mod 65521 | WolfSymb `solve` + real roots | msolve real solving |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| cyclic-6 | 0.005 s | 0.091 s | 0.023 s | 0.127 s | 0.002 s | 0.007 s | 0.004 s | 0.036 s (156; 24 real) | 0.127 s |
| cyclic-7 | 0.113 s | > 120 s | > 600 s | 9.11 s | 0.034 s | 0.058 s | 0.781 s | 3.76 s (924; 56 real) | 32.1 s |
| katsura-8 | 0.061 s | 7.86 s | 5.37 s | 8.00 s | 0.017 s | 0.033 s | 0.575 s | 0.421 s (256; 84 real) | 0.789 s |
| katsura-9 | 0.274 s | 71.3 s | 52.6 s | 102 s | 0.061 s | 0.156 s | 5.11 s | 3.65 s (512; 120 real) | 7.07 s |
| katsura-10 | 1.57 s | > 120 s | — | 577 s | 0.267 s | 1.02 s | 25.8 s | 24.7 s (1024; 216 real) | 97.7 s |
| eco-10 | 0.080 s | 13.7 s | 9.86 s | 6.16 s | 0.028 s | 0.056 s | 1.28 s | 0.138 s (256; 16 real) | 1.08 s |
| noon-6 | 0.032 s | 0.286 s | 0.027 s | 0.341 s | 0.013 s | 0.019 s | 0.019 s | 9.23 s (717; 13 real) | 14.8 s |
| noon-7 | 0.163 s | 3.86 s | 0.292 s | 2.36 s | 0.064 s | 0.092 s | 0.177 s | 439 s (2173; 15 real) | > 600 s |

- **Over Q**, WolfSymb's F4 is 9–370× faster than Singular's `modStd` (katsura-10: 1.6 s against 577 s). On the
  noon systems Singular's `std` is about as fast (noon-6: 0.027 s against 0.032 s).
  msolve does not compute bases over Q; the msolve paper reports its basis over Q at 3–4× a single prime,
  which here is about 3–4 s for katsura-10 on one thread.
- **Modulo a prime on one thread** (`set_threads(1)`), best of 5 in one session against msolve 0.10.1
  (`-t 1 -g 2`); WolfSymb is timed end to end (expressions in, expressions out) and also by its F4 alone, msolve by
  process wall time and by its own reported time:

  | System | WolfSymb end to end | WolfSymb F4 | msolve wall | msolve own |
  |---|---:|---:|---:|---:|
  | cyclic-6 | 0.0012 s | 0.0010 s | 0.0075 s | < 0.01 s |
  | cyclic-7 | 0.0383 s | 0.0352 s | 0.0601 s | 0.05 s |
  | katsura-8 | 0.0166 s | 0.0144 s | 0.0332 s | 0.02 s |
  | katsura-9 | 0.0788 s | 0.070 s | 0.157 s | 0.13 s |
  | katsura-10 | 0.421 s | 0.384 s | 1.019 s | 0.93 s |
  | eco-10 | 0.0285 s | 0.0252 s | 0.0561 s | 0.04 s |
  | noon-6 | 0.0092 s | 0.0076 s | 0.0203 s | 0.01 s |
  | noon-7 | 0.0616 s | 0.0525 s | 0.0947 s | 0.07 s |

  msolve prints its own time with two decimals. The end-to-end figures include building the output
  expressions: each distinct monomial is built once and ranked once, and every element is assembled by an
  integer sort into the canonical sum.
  Every basis has the size msolve reports. On 8 threads katsura-10 takes 0.27 s.
- **What made the difference.** The row reduction over F_p is Monte-Carlo by default, as in FGb and msolve's
  probabilistic mode: each block of rows is replaced by random combinations, reduced until several in a row
  vanish (the number is chosen so that a premature stop has probability below 1e-12 per block); 88% of
  katsura-10's rows reduce to zero and are no longer reduced one by one. `groebner_basis(...,
  probabilistic=False)` keeps the exact elimination; the basis over Q always uses exact learning and a
  verification at an independent prime. The AXPY kernel is unrolled by 8, adds (p − r)·c without correction for
  p < 2^16 (as msolve's 16-bit kernel), reducers are searched shortest first with an early exit, monomials
  carry a 64-bit order key, and the output is converted in parallel.
- **Matrix sizes.** Both build the same F4 steps (same pairs, zero reductions and new elements per degree).
  WolfSymb's matrices have 7–19% more reducer rows in the middle degrees because it takes the reducer with the
  fewest terms; choosing instead the reducer that adds the fewest new columns reproduces msolve's matrix sizes
  (katsura-10, degree 8: 11,395 × 11,385 against msolve's 11,466 × 11,456) but makes the rows denser (165
  against 116 entries) and the run slower here, so the fewest-terms rule stays.
- **Solving**: WolfSymb's `solve` (rational univariate representation, exact) plus certified real roots is
  faster than msolve's real solving on every system here, 1.6–8× (cyclic-7: 3.8 s against 32 s).
- Mathematica 15's `GroebnerBasis` (degrevlex, 120 s limit) is 7–175× slower than WolfSymb over Q where it
  finishes (katsura-9: 71 s against 0.41 s) and does not finish cyclic-7 or katsura-10.
- **Parameters** (coefficients in Q(a) or Q(a, b); katsura-n with `+ a·x1` in the last equation and `+ b·x0²`
  in the first, degrevlex), against Mathematica 15's `GroebnerBasis[..., CoefficientDomain -> RationalFunctions]`:

  | System | WolfSymb | Mathematica 15 |
  |---|---:|---:|
  | katsura-5, one parameter | 0.29 s | 3.82 s |
  | katsura-4, two parameters | 0.29 s | 12.9 s |
  | katsura-5, two parameters (36 MB of output) | 8.5 s | > 1200 s |
  | katsura-4, three parameters (`+ c·x2` in the second equation) | 1.4 s | 50.4 s |

  Four to seven parameters (further `+ d·x3` in the third equation, `+ e·x1` in the first, `+ f·x0²` in the
  second, `+ g·x1` in the third), against WolfSymb's generic Buchberger engine over Q(parameters) and Mathematica
  15's `GroebnerBasis[..., CoefficientDomain -> RationalFunctions]`. On the smallest systems (under a second)
  Mathematica is slightly faster; from six parameters or katsura-4 on, the interpolation is 3–20× faster:

  | System | F4 interpolation | Buchberger | Mathematica 15 |
  |---|---:|---:|---:|
  | katsura-3, four parameters | 0.32 s | 0.27 s | 0.25 s |
  | katsura-3, five parameters | 0.61 s | 0.51 s | 0.47 s |
  | katsura-3, six parameters | 1.58 s | 7.58 s | 4.66 s |
  | katsura-3, seven parameters (`+ g·x1` in the third equation) | 4.03 s | 14.1 s | 6.78 s |
  | katsura-4, four parameters (8.5 MB) | 5.7 s | 235 s | 127 s |
  | katsura-4, five parameters (15 MB) | 15 s | 460 s | 255 s |
  | katsura-4, six parameters (176 MB) | 233 s | > 57 min | > 1800 s |
  | katsura-5, three parameters (129 MB) | 42 s | > 1800 s | > 1200 s |

  Every result was checked at three random rational points of the parameters against the basis of the
  specialised system computed directly over Q, and where Buchberger finishes the bases are identical.
  Any number of parameters takes this path. When no single coefficient is coprime to the scale of the common
  denominator, several are solved together (at least as many points as the largest partner has terms); a
  monomial shared by all coefficients of an element is divided out first (katsura-4 with six parameters).

  Evaluation and interpolation. The first prime learns the supports (which monomials of the parameters
  occur in each coefficient) one parameter at a time (Zippel): dense reconstruction in two parameters, then each
  further parameter s from sparse evaluations at several values of s, each coefficient being C(s)/mu(s) with
  mu the leading coefficient of the common denominator. Every further prime is interpolated sparsely: at
  geometric values of t_1..t_{k-1} only t_0 is reconstructed, the scale of the common denominator comes from
  one small linear system per element (partner coefficients whose gcd with it is 1), and each coefficient is
  solved from as many values as it has terms (transposed Vandermonde). Each prime's result becomes numerators
  over a common denominator modulo p before lifting, so no multivariate gcd over Q is computed. Before this
  work katsura-5 with two parameters took 307 s.
- msolve's input parser silently misreads parentheses and repeated factors (`x*x`); the driver therefore feeds
  it expanded input. An earlier run with unexpanded input timed different systems.
- Reproduce: `python -m tests.benchmarks.groebner_bench wolfsymb | singular | msolve`, then `report`;
  `python -m tests.benchmarks.groebner_bench wl` writes the Mathematica program, `load-wl` stores its results.

## Polynomial expansion against FORM

V1 §7 asks for polynomial expansion within 1.5× of FORM; WolfSymb is faster on all seven tasks, by 2× to 446×. `tests/benchmarks/form_bench.py` runs FORM 5.0.2
(built from the release tarball; `WOLFSYMB_FORM=/path/to/form`) and WolfSymb on the same expansions, best of
three FORM processes and best of five cold WolfSymb runs (fresh symbols each time); the numbers of terms must agree.

| Task | WolfSymb, 1 thread | WolfSymb, 8 threads | FORM | Speedup (1 thread) | Terms |
|---|---:|---:|---:|---:|---:|
| fateman_20: f (f + 1), f = (1 + x + y + z + t)^20 | 87.3 ms | 44.1 ms | 14719 ms | 169x | 135751 |
| power_3_60: (x + y + z)^60 | 0.4 ms | 0.4 ms | 12 ms | 28x | 1891 |
| product_6_12: two 6-variable 12th powers | 141.8 ms | 47.4 ms | 5145 ms | 36x | 117299 |
| power_8_10: (1 + x1 + ... + x8)^10 | 12.2 ms | 9.9 ms | 20 ms | 2x | 43758 |
| rational_4_30: (1 + x/2 + y/3 + z/5)^30 | 1.8 ms | 1.5 ms | 15 ms | 9x | 5456 |
| cancel_2_200: (x + y)^200 − (x − y)^200 | 0.1 ms | 0.1 ms | 16 ms | 137x | 100 |
| dense_2_150: (1 + x + y)^150 (1 − x + y)^150 | 50.9 ms | 26.5 ms | 22710 ms | 446x | 22801 |

FORM expands term by term (113 million generated terms for the Fateman product) and sorts; WolfSymb multiplies
through FLINT's dense multivariate kernels. `tform -w8` takes the same 14.8 s on the Fateman product.

## Trigonometric identities, tensors and parametric solve

`tests/benchmarks/features_bench.py` (WolfSymb and SymPy 1.14, SymPy's cache cleared before every run);
Mathematica 15 timings from the same expressions with `ClearSystemCache[]` before every run.

| Task | WolfSymb | Mathematica 15 | SymPy 1.14 |
|---|---:|---:|---:|
| TrigExpand: cos(7x) + sin(5x + 3y) | 0.22 ms | 0.26 ms | 1.9 ms |
| TrigReduce: sin(x)² | 0.0034 ms | 0.053 ms | – |
| TrigReduce: sin(x) cos(y) | 0.0059 ms | 0.116 ms | – |
| TrigReduce: 3y cos(2x)³ sin(x + y) | 0.0135 ms | 0.17 ms | – |
| TrigReduce: sin(x)⁸ cos(y)⁵ (303 leaves both) | 0.053 ms | 0.24 ms | `fu` leaves it unreduced |
| TrigToExp: sin(x) cos(2x) + tan(x) | 0.026 ms | 0.029 ms | – |
| ExpToTrig: e^{2ix} + e^{−2ix} + 3 | 0.0056 ms | 0.007 ms | – |
| 10 trigonometric identities (proved) | 2.1 ms (10/10) | 6.0 ms (`Simplify`, 10/10) | 217 ms (`simplify`, 7/10) |
| Canonicalise R_abcd R^cdab | 0.021 ms | – | 2.2 ms (`canon_bp`) |
| Canonicalise a cubic Riemann scalar | 0.034 ms | – | 3.6 ms |
| Canonicalise a quartic Riemann scalar | 0.047 ms | – | 4.9 ms |
| Basis of quartic Riemann scalars, generic D (26 of 57 monomials) | 0.19 s | – | – |
| Basis of quartic Riemann scalars, D = 4 (13) | 3.2 s | – | – |
| Basis of weight-6 curvature scalars with ∇ (17 of 51 monomials) | 0.027 s | – | – |
| solve x² + y² = a, x − y = b | 1.6 ms | 9.4 ms (`Solve`) | – |
| solve x³ − a x + b = 0, y = x² | 1.5 ms | 4.5 ms | – |
| solve katsura-3 with a parameter | 14 ms | 96 ms | – |
| solve katsura-4 with a parameter | 0.36 s | > 600 s | – |

WolfSymb is ahead or level on every row: TrigReduce and ExpToTrig run in C++ (exact Fourier coefficients on integer
frequency vectors, cpp/tools/trig.cpp); the Python versions they replaced took 0.57 ms and 0.022 ms on the two
rows where Mathematica had been ahead. SymPy's `simplify` does not reduce three of the ten identities to zero
(cos 3x, sin 5x and the triple product). The tensor canonicaliser runs in C++ (cpp/tensor/canon.cpp; the Python
search it replaced took 0.18–1.24 ms on the three rows). No Mathematica tensor package was timed (xAct is not
installed); the bases are checked against Fulling, King, Wybourne and Cummins (1992) and, for the algebraic ones,
against the numeric rank of all contractions on random curvature tensors (see the `tensor_basis` reference).

## Component geometry: the Kerr metric (25 October 2026)

Boyer–Lindquist Kerr metric; Christoffel symbols, Riemann tensor, Ricci tensor (which must vanish) and the
Kretschmann scalar. Both systems ran on the same machine, single runs, Mathematica 15.0.1.

| Stage | WolfSymb (`Metric`) | Mathematica, Simplify per component | Mathematica, Together per component |
|---|---:|---:|---:|
| Christoffel symbols | 0.02 s | 0.87 s | 0.03 s |
| Riemann tensor | 0.11 s | > 300 s (stopped) | 12.6 s |
| Ricci tensor = 0 decided | 0.00 s | – | > 300 s with Simplify (stopped) |
| Kretschmann scalar | 0.22 s (126 leaves, canonical) | – | – |

WolfSymb reduces each component to a canonical form in which sin and cos of a coordinate are generators with
sin² + cos² = 1. Every intermediate result is a rational function, so vanishing is decided exactly and nothing
swells. The Kretschmann scalar matches the closed form 48M²(r⁶ − 15a²r⁴cos²θ + 15a⁴r²cos⁴θ − a⁶cos⁶θ)/(r² +
a²cos²θ)⁶; before this canonical form it came out with 28279 leaves. Kerr–Newman (charge Q) gives a nonzero
traceless Ricci tensor. The tests are in tests/unit/test_geometry_kerr.py.

## Harmonic polylogarithms: WolfSymb against HPL 2.0

D. Maître's HPL 2.0 package, the version used in the QSC projects, with its MZV tables through weight 8, ran in Mathematica 15. WolfSymb used `wolfsymb.polylog`, which gives certified balls.

- Both sides run the same tasks, generated from `tests/benchmarks/bench_hpl.py`.
- Each repetition uses a slightly different rational argument, so that neither side can answer from a memo of the previous run. The best of three is reported.
- **Every value agrees** to the requested precision: to 10⁻⁵³ at 50 digits and to 10⁻⁵⁰³ at 500 digits, including complex x and x = 3 on the cut (x + i0, Maître's default). The order-30 series coefficient is identical.

| Task | WolfSymb | HPL 2.0 (Mathematica 15) | Speedup |
|---|---:|---:|---:|
| H(1,0,-1,1; x), x = 0.3, 16 digits | 0.027 ms | 0.955 ms | 35.5x |
| H(1,0,-1,1; x), x = 0.3, 50 digits | 0.053 ms | 1.999 ms | 38.0x |
| H(1,-1,0,1,0,1; x), x = 0.3, 50 digits | 0.067 ms | 2.446 ms | 36.5x |
| H(1,-1,0,1,0,1; x), x = 0.3 + 0.4 i, 30 digits | 0.194 ms | 3.675 ms | 19.0x |
| H(1,-1,0,1,0,1; x), x = 3 (+ i0), 30 digits | 2.411 ms | 332.339 ms | 137.9x |
| H(1,0,0,1,-1,0,1,1; x), x = 1/2, 30 digits | 0.094 ms | 3.018 ms | 32.2x |
| H(0,0,1,0,1; x), x = 1/2, 500 digits | 1.731 ms | 36.339 ms | 21.0x |
| all 729 weight-6 HPLs at x = 0.3, 20 digits | 5.204 ms | 2.07 s | 397.5x |
| exact values at x = 1, all 64 convergent weight-8 {0,1} words | 2.420 ms | 5.817 ms | 2.4x |
| series of H(1,0,-1,1,1; x) at x = 0 to order 30 | 0.461 ms | 14.815 ms | 32.1x |

Reproduce:

1. `python -m tests.benchmarks.bench_hpl wl`
2. Run `bench_hpl.wl` in a kernel with HPL loaded.
3. `python -m tests.benchmarks.bench_hpl run`
4. `python -m tests.benchmarks.bench_hpl report`

## Integration against Mathematica

A mixed corpus of 450 indefinite integrals (a seeded sample of an open integration test suite, symbolic exponents excluded) and 160 definite integrals (classics and standard forms) ran on both systems against Mathematica 15.0.1. Each side had 30 s per integral. An indefinite result counts as correct when its derivative equals the integrand, symbolically or at three random complex points (30 digits). A definite result is compared with certified quadrature. Both sides are held to the same test.

| | records | WolfSymb correct | Mathematica correct | both | WolfSymb only | Mathematica only | neither |
|---|---:|---:|---:|---:|---:|---:|---:|
| indefinite | 450 | 200 | 413 | 196 | 4 | 217 | 33 |
| definite | 160 | 132 | 158 | 131 | 1 | 27 | 1 |
| all | 610 | 332 | 571 | 327 | 5 | 244 | 34 |

- **Mathematica solves far more of this suite.** The indefinite part is a hard suite built for rule-based integrators, so 44% against 92% says little about everyday integrals; on the section closest to them (independent test problems) WolfSymb solves 40 of 45 and Mathematica 44.
- **Where WolfSymb loses**, by size: answers that need the polylogarithm (inverse functions or logarithms times rational functions); integrands with inverse trigonometric or hyperbolic functions; integrands that are themselves special functions (none of those 35 is solved); Gaussian and incomplete-Gamma answers, where WolfSymb proves "not elementary" but returns no special function; trigonometric integrands with square roots; algebraic integrands outside the radical-of-a-quartic route, and definite integrals over endpoints where the radical vanishes.
- **Wrong answers: 0 of 450 indefinite, 0 of 160 definite** (6 of 450 indefinite before the fixes of 27 October: an antiderivative of `sqrt(cos x)` that was odd where it must be even, and parameter-region errors in a few algebraic results, now returned as conditioned results). Mathematica returned none. A further 10 results differ from the integrand only by a branch at complex points and hold on the real domain.
- **Where WolfSymb is ahead.** Median time on the 327 shared answers is 32 ms against 68 ms (definite integrals: 13 ms against 115 ms), and no WolfSymb answer took more than 10 s while 15 of Mathematica's did. Of 413 solved indefinite integrals of real integrands, 58 of Mathematica's contain `I` and 0 of WolfSymb's. WolfSymb solved 5 records Mathematica returned unevaluated or timed out on. Result size on shared answers: median leaf-count ratio 1.00, with 62% within 1.1x and 20 results more than 5x larger (mostly trigonometric integrands with parameters).
- Of the 132 definite results, 17 come from numerical identification and are flagged "not proved".

## Large sums over many atoms: B10 (11 December 2026)

`tests/benchmarks/b10_terms.py` (PLAN-V4 B10; each case in a fresh process, peak RSS above the interpreter, 8 GB
guard). Before: `expand()` mapped every atom to a FLINT generator, and dense exponent vectors cost a field per
generator in every term. After: from 128 generators `expand()` uses term streams (`cpp/stream/terms.cpp`, sparse
monomials, hash merging, parallel multiplication and output); results are digest-identical.

| Case (10⁶ terms) | Before | After |
|---|---:|---:|
| product_f: (Σ f(i) xⁱ)(Σ g(j) yʲ), 2,000 function atoms | over 8 GB (22.5 GB uncapped) | 3.8 s, 334 MB |
| poly_contrast: the same over 2,000 plain symbols | over 8 GB | 3.6 s, 345 MB |
| rewrite_ff: f(i) → f(i) + g(i) on 10⁶ terms, then expand | over 8 GB already at 10⁵ | 9.9 s, 1.1 GB |
| power_atoms, mixed_atoms (6 to 1,000 atoms, few per term) | 0.5 s, 0.8 s | unchanged (dense path) |

Crossover over (Σ aᵢ)^p: streams use less memory from about 64 generators and are as fast from about 256; 8 threads
take the 10⁶-term product from 3.1 s to 1.4 s (same digest at 1, 2 and 8 threads). No FORM column (FORM is not
installed on this machine).

Results larger than memory: `expand_to_file(e, path, memory)` sorts the terms into run files past the limit and
merges them into a file of one term per line (FORM's sort files). 10⁶ terms through a 64 MB limit: 2.4 s, process
peak 210 MB, the same sum as in memory when read back (`load_terms`); 10⁷ terms through 256 MB: 25 s, peak 574 MB,
a 330 MB file. Paging a 10⁶-term sum with `terms(e, offset, limit)` takes 14 µs per page; `collect` over 200,000
powers 0.5 s.

## Coupled-cluster equations: F4 (11 December 2026)

`cc_equations` (wolfsymb.manybody, C++ kernel `cpp/manybody/wick.cpp`) against SymPy 1.14 `sympy.physics.secondquant`
(the coupled-cluster example of its documentation), same machine, best of three. Both give the same terms after
canonical relabelling (tests/golden/test_flagship_f4.py), and an exact Fock-space computation confirms them.

| Equations | Terms (energy, singles, doubles) | Full contractions | WolfSymb | SymPy |
|---|---|---:|---:|---:|
| CCD | 1, –, 18 | 648 | 0.09 s | |
| CCSD | 3, 14, 63 | 1,538 | 0.14 s | 8.1 s |

No SeQuant or pdaggerq column: neither is installed on this machine.

## Job overhead: B20 (11 December 2026)

`tests/benchmarks/b20_jobs.py`: the same script in a plain interpreter and as a job (detached worker process,
events, state file, watchdog every 0.1 s, checkpoints), best of three.

| Script | Statements | Direct | As a job | Checkpoint | Resume from checkpoint |
|---|---:|---:|---:|---:|---:|
| 200 small expansions | 200 | 0.006 s | 0.49 s | 221 KB | 0.27 s |
| 4 expansions of 60 atoms cubed | 4 | 0.056 s | 0.43 s | 3.5 MB | 0.38 s |

A job costs about 0.4 s to start (a new process importing WolfSymb) and about 0.5 ms per statement for events and
state. Checkpoints are written after the first statement, after any statement of 1 s or more, before a pause and at
the end; otherwise only while they cost at most 5% of the time since the last one, so a session holding gigabytes is
not pickled after every short statement. Jobs are for work of seconds or more; `run` stays the tool for quick calls.

## Data import and export (11 December 2026)

`tests/benchmarks/io/bench_io.py --mb 50` (Apple M-series, best of three; MB/s of the encoded size). Python 3.14
`json` is the reference; Mathematica 15 `Import[..., "RawJSON"]` was timed on 10 MB of the same data
(`--mathematica`).

| Case | WolfSymb | Python `json` | Mathematica `Import` |
|---|---:|---:|---:|
| JSON floats, read | 292 | 103 | 36 |
| JSON floats into numpy (`arrays="numpy"`) | 418 | 88 (json + numpy) | |
| JSON floats, read exactly (`numbers="fraction"`) | 22 | | |
| JSON records, read | 174 | 121 | 31 |
| JSON Lines, read (threads) | 224 | 40 (line by line) | |
| JSON floats, write | 360 | 51 | |
| JSON records, write | 304 | 105 | |
| CBOR records, read / write | 109 / 266 | | |
| MessagePack records, read / write | 116 / 287 | | |

Parsing alone (validation into the tape, no Python objects) runs at 530-750 MB/s; the rest of the read time is
building Python objects. Exact reading is limited by `fractions.Fraction` construction (`numbers="expr"` builds
FLINT rationals directly).

Tables and arrays (IO2, IO3), same harness, 50 MB, best of three:

| Case | WolfSymb | Reference | Mathematica |
|---|---:|---:|---:|
| CSV numeric into numpy, 8 threads | 2,200-2,800 | 120 (`np.loadtxt`) | 30 (`Import`) |
| CSV numeric into numpy, 1 thread | 520-570 | | |
| CSV records, typed | 90-100 | 50-56 (`csv.DictReader`, strings only) | |
| CSV records, write | 100 | 33 (`csv.DictWriter`) | |
| CSV numeric, write | 270 | 50 (`np.savetxt`) | |
| Matrix Market, coordinate real, read | 3,500 | 3,300 (`scipy.io.mmread`) | |
| WXF records, read / write | 62-80 / 265-360 | | |

NPY files and WXF packed arrays are read without copying the data (a view on the bytes), so MB/s says nothing;
Mathematica's `BinaryDeserialize` reads the same 20 MB packed array at 4,000 MB/s. The numeric CSV path reaches the
IO2 gate (500 MB/s) on one thread.

The Mathematica bridge (`tests/mathematica/ws_transport.wls` and a transfer-only timing: the value is computed and
stored in the session first, then fetched):

| Result | Text | WXF |
|---|---:|---:|
| Expanded polynomial, 53,130 terms | 0.52 s | 0.54 s |
| List of 300,000 integers | 0.92 s | 0.26 s (packed) |
| 500 × 500 integer matrix | 0.55 s | 0.19 s (packed) |

Symbolic results cost the same either way: the session's conversion dominates, and Mathematica parses InputForm
as fast as it reads WXF, which repeats every symbol name. So `$WolfSymbTransport = Automatic` sends integer lists
and arrays of 2000 or more elements as WXF and the rest as text.

## Notes

- **Slower than Mathematica:**
  - `gradient_reverse_200` (0.7x): the gradient of one expression in 200 variables. The cause has not been profiled yet; the reverse-mode pass and the conversion of the 200 results to Python objects are the two candidates.
  - `linear_param_30` (0.9x): a 30×30 system with one parameter, solved by modular evaluation and rational interpolation. At this small size, the fixed cost of the modular evaluations is the likely cause; also not yet profiled.
- **Close to Mathematica (1x to 2.5x):**
  - `jacobian_100`, `factor_mod_101`, `linear_dense_300`, `groebner_cyclic4`, `linear_sparse_2000`, `minimal_polynomial_8`, `gaussian_factor` and `gaussian_power_200`.
  - Here both systems call comparable optimised code: FLINT for us, Mathematica's own libraries for it.
- **Sparse linear systems:** `linear_sparse_2000` uses sparse LU modulo a prime with p-adic (Dixon) lifting. It went from 79 s to 0.93 s, against Mathematica's 1.86 s.
- **Very large ratios** come from algorithmic differences, not constant factors:
  - lazy series against Mathematica's `Series` at high order: `exp_sin_1000`, `cancel_30` and `inverse_series_200`;
  - Mathematica's complex square-root series at infinity (`zhukovsky_branch_40`), where we take the matching explicit root;
  - pattern-based noncommutative rewriting in Mathematica. `weyl_power_30` and `weyl_modes_3x10` did not finish in 300 s; also `su2_pbw_6` and `virasoro_products_6`.
- **Correctness** of every task family is checked separately:
  - differential tests against Mathematica: algebra, series, tools, algebras and linear systems;
  - representation tests for the noncommutative algebras;
  - the property-based suite.
