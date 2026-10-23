# Benchmarks

Status of the V1 benchmark suite (milestones M1 kernel, M2 series, M3 algebras). The V1 targets are a median speedup over Mathematica of at least 10x, with no task more than 2x slower.

**Result: median 15.5x over 30 tasks. Every task is faster than Mathematica; the closest is `jacobian_100` at 1.1x.**

## Method

- Tasks follow the families of V1 §7: polynomial expansion, rational functions, univariate and asymptotic series, multivariate and ε series, derivatives, limits, commutative quotients and noncommutative algebras. Sizes are the realistic ones from that section.
- Each task is timed as the best of three runs. Mathematica's caches are cleared with `ClearSystemCache[]` before every run.
- A Mathematica task over 5 s runs once, and 300 s is the time limit.
- WolfSymb is timed from Python, so the timings include the Python call and the conversion of results to Python objects.
- Machine: Apple M5 Max (arm64), macOS, with other work running. WolfSymb runs on FLINT 3.6 with 4 threads; Mathematica is version 15.
- Mathematica has no built-in noncommutative rewriting. Its algebra tasks use a straightforward user-level implementation (rewrite rules on word heads, binary powering), as the "NCAlgebra-style rules" comparison in V1 §7 intends.
- Reproduce with `just bench-suite`, then run `tests/benchmarks/suite.wl` in a Wolfram kernel, then `just bench-report`.

## Results

| Milestone | Task | WolfSymb | Mathematica 15 | Speedup |
|---|---|---:|---:|---:|
| M1 | fateman_20 | 55.205 ms | 1.61 s | 29.1x |
| M1 | gaussian_power_200 | 7.273 ms | 19.337 ms | 2.7x |
| M1 | collect_product | 0.722 ms | 7.861 ms | 10.9x |
| M1 | together_50 | 5.318 ms | 86.216 ms | 16.2x |
| M1 | cancel_300 | 0.164 ms | 1.435 ms | 8.8x |
| M1 | gcd_trivariate | 0.484 ms | 2.064 ms | 4.3x |
| M1 | factor_trivariate | 0.370 ms | 1.209 ms | 3.3x |
| M2 | exp_sin_1000 | 34.135 ms | 4.95 s | 145.1x |
| M2 | nested_200 | 4.336 ms | 213.319 ms | 49.2x |
| M2 | rational_10000 | 2.944 ms | 32.710 ms | 11.1x |
| M2 | cancel_30 | 0.082 ms | 21.521 ms | 262.1x |
| M2 | alpha_power_40 | 1.148 ms | 45.056 ms | 39.2x |
| M2 | zhukovsky_explicit_40 | 0.124 ms | 1.977 ms | 15.9x |
| M3 | zhukovsky_branch_40 | 0.753 ms | 17.55 s | 23296.0x |
| M2 | gamma_eps_8 | 4.608 ms | 249.488 ms | 54.1x |
| M3 | weighted_g_u_16 | 0.228 ms | 0.682 ms | 3.0x |
| M2 | jacobian_100 | 0.526 ms | 0.566 ms | 1.1x |
| M2 | diff_10_nested | 0.178 ms | 0.615 ms | 3.4x |
| M2 | limit_tan_sin | 0.069 ms | 7.347 ms | 106.5x |
| M2 | limit_infinity | 0.037 ms | 3.524 ms | 95.3x |
| M3 | zhukovsky_reduce_20 | 3.921 ms | 58.740 ms | 15.0x |
| M3 | zhukovsky_basis | 0.034 ms | 0.341 ms | 10.0x |
| M3 | momentum_reduce | 0.248 ms | 3.013 ms | 12.2x |
| M3 | groebner_cyclic4 | 0.147 ms | 0.279 ms | 1.9x |
| M3 | minimal_polynomial_8 | 0.138 ms | 0.344 ms | 2.5x |
| M3 | weyl_power_30 | 51.638 ms | > 300 s (time limit) | > 5809.7x |
| M3 | su2_pbw_6 | 0.335 ms | 4.48 s | 13387.8x |
| M3 | virasoro_products_6 | 12.322 ms | 28.56 s | 2317.8x |
| M3 | clifford_4d_10 | 0.007 ms | 0.114 ms | 16.8x |
| M3 | shift_power_12 | 1.362 ms | 11.488 ms | 8.4x |

Median speedup over 30 tasks: **15.5x** (gate: >= 10x; passed).

## Notes

- **Closest tasks:**
  - `jacobian_100`: Mathematica's `D` on a list is very fast, and building 10,000 Python objects costs us about 0.25 ms;
  - `groebner_cyclic4`: a small Buchberger run against Mathematica's optimised Gröbner code;
  - `weighted_g_u_16`, `minimal_polynomial_8`, `gaussian_power_200`, `diff_10_nested`, `factor_trivariate`, `gcd_trivariate`: 2x to 4.5x.
- **Very large ratios** come from algorithmic differences, not constant factors:
  - lazy series against Mathematica's `Series` at high order (`exp_sin_1000`, `cancel_30`);
  - Mathematica's complex square-root series at infinity (`zhukovsky_branch_40`, where we take the matching explicit root);
  - pattern-based noncommutative rewriting in Mathematica (`weyl_power_30` did not finish in 300 s; `su2_pbw_6`, `virasoro_products_6`).
- **Correctness** of every task family is checked separately:
  - differential tests against Mathematica: algebra, series, tools and algebras;
  - representation tests for the noncommutative algebras;
  - the property-based suite.
