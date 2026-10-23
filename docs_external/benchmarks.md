# Benchmarks

Status of the V1 benchmark suite after milestone M3 (kernel, series, algebras). The V1 targets are a median speedup over Mathematica of at least 10x, with no task more than 2x slower.

**Result: median 13.1x over 30 tasks. The slowest task (`jacobian_100`) is 1.4x slower than Mathematica. Both targets are met.**

## Method

- Tasks follow the families of V1 §7: polynomial expansion, rational functions, univariate and asymptotic series, multivariate and ε series, derivatives, limits, commutative quotients and noncommutative algebras. Sizes are the realistic ones from that section.
- Each task is timed as the best of three runs. Mathematica's caches are cleared with `ClearSystemCache[]` before every run.
- A Mathematica task over 5 s runs once, and 300 s is the time limit.
- WolfSymb is timed from Python, so the timings include the Python call and the conversion of results to Python objects.
- Machine: Apple M5 Max (arm64), macOS. WolfSymb runs on FLINT 3.6 with 4 threads; Mathematica is version 15.
- Mathematica has no built-in noncommutative rewriting. Its algebra tasks use a straightforward user-level implementation (rewrite rules on word heads, binary powering), as the "NCAlgebra-style rules" comparison in V1 §7 intends.
- Reproduce with `tests/benchmarks/suite.py`: `wl` writes the Mathematica program, `run` times WolfSymb, and `report` prints this table.

## Results

| Milestone | Task | WolfSymb | Mathematica 15 | Speedup |
|---|---|---:|---:|---:|
| M1 | fateman_20 | 54.339 ms | 1.61 s | 29.6x |
| M1 | gaussian_power_200 | 14.682 ms | 19.337 ms | 1.3x |
| M1 | collect_product | 1.559 ms | 7.861 ms | 5.0x |
| M1 | together_50 | 5.287 ms | 86.216 ms | 16.3x |
| M1 | cancel_300 | 0.174 ms | 1.435 ms | 8.2x |
| M1 | gcd_trivariate | 1.024 ms | 2.064 ms | 2.0x |
| M1 | factor_trivariate | 0.827 ms | 1.209 ms | 1.5x |
| M2 | exp_sin_1000 | 34.400 ms | 4.95 s | 144.0x |
| M2 | nested_200 | 4.365 ms | 213.319 ms | 48.9x |
| M2 | rational_10000 | 2.997 ms | 32.710 ms | 10.9x |
| M2 | cancel_30 | 0.083 ms | 21.521 ms | 257.9x |
| M2 | alpha_power_40 | 2.466 ms | 45.056 ms | 18.3x |
| M2 | zhukovsky_explicit_40 | 0.215 ms | 1.977 ms | 9.2x |
| M3 | zhukovsky_branch_40 | 3.116 ms | 17.55 s | 5632.6x |
| M2 | gamma_eps_8 | 4.295 ms | 249.488 ms | 58.1x |
| M3 | weighted_g_u_16 | 0.672 ms | 0.682 ms | 1.0x |
| M2 | jacobian_100 | 0.777 ms | 0.566 ms | 0.7x |
| M2 | diff_10_nested | 0.172 ms | 0.615 ms | 3.6x |
| M2 | limit_tan_sin | 0.063 ms | 7.347 ms | 116.1x |
| M2 | limit_infinity | 0.042 ms | 3.524 ms | 84.8x |
| M3 | zhukovsky_reduce_20 | 3.866 ms | 58.740 ms | 15.2x |
| M3 | zhukovsky_basis | 0.038 ms | 0.341 ms | 9.0x |
| M3 | momentum_reduce | 0.520 ms | 3.013 ms | 5.8x |
| M3 | groebner_cyclic4 | 0.153 ms | 0.279 ms | 1.8x |
| M3 | minimal_polynomial_8 | 0.318 ms | 0.344 ms | 1.1x |
| M3 | weyl_power_30 | 49.753 ms | > 300 s (time limit) | > 6029.9x |
| M3 | su2_pbw_6 | 0.309 ms | 4.48 s | 14513.2x |
| M3 | virasoro_products_6 | 13.344 ms | 28.56 s | 2140.3x |
| M3 | clifford_4d_10 | 0.007 ms | 0.114 ms | 17.4x |
| M3 | shift_power_12 | 1.824 ms | 11.488 ms | 6.3x |

Median speedup over 30 tasks: **13.1x** (gate: >= 10x; passed).

## Notes

- **Where we lose or tie:**
  - `jacobian_100` (Mathematica's `D` on a list is very fast, and building 10,000 Python objects costs us about 0.25 ms);
  - `minimal_polynomial_8` (Mathematica uses algebraic-number arithmetic; we use linear algebra in the quotient ring);
  - `weighted_g_u_16`, `gaussian_power_200` (dense univariate-like powers, where Mathematica is also fast), `factor_trivariate`, `groebner_cyclic4` and `gcd_trivariate`.
  All of them are within 2x.
- **Very large ratios** come from algorithmic differences, not constant factors:
  - lazy series against Mathematica's `Series` at high order (`exp_sin_1000`, `cancel_30`);
  - Mathematica's complex square-root series at infinity (`zhukovsky_branch_40`, where we take the matching explicit root);
  - pattern-based noncommutative rewriting in Mathematica (`weyl_power_30` did not finish in 300 s; `su2_pbw_6`, `virasoro_products_6`).
- **Correctness** of every task family is checked separately:
  - differential tests against Mathematica: algebra, series, tools and algebras;
  - representation tests for the noncommutative algebras;
  - the property-based suite.
