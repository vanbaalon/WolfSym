# Benchmarks

Status of the V1 benchmark suite (milestones M1 kernel, M2 series and derivatives, M3 algebras, M4 linear systems and code generation). The V1 targets are a median speedup over Mathematica of at least 10x, with no task more than 2x slower.

**Result: median 12.6x over 40 tasks. Two tasks are slower than Mathematica, both within the 2x limit: `linear_param_30` at 0.9x and `gradient_reverse_200` at 0.7x.**

By milestone, the median speedup is:

- kernel (M1): 4.6x;
- series and derivatives (M2): 52.3x;
- algebras (M3): 15.9x;
- linear systems and code generation (M4): 1.7x.

Against the Python systems, the medians are:

- SymPy: 508x over the 25 tasks it runs;
- SymEngine: 4.3x over the 9 tasks it supports, with the closest at 1.5x.

## Method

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

## Results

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

Median speedup over Mathematica, 40 tasks: **12.6x** (gate: >= 10x; passed).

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
