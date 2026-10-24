# Review sheet: notebook-inspired multi-step simplification examples

Assistant-designed constructions inspired by motifs in 100 arXiv hep-th notebooks (structure only; nothing copied). Every trace is replayable v2 actions, re-executed exactly; endpoints pass exact kernel equality and eight independent domain-guarded evaluations. Every example beats every one-shot root operation and every single catalogue action. **Human review pending**; records are `split="unassigned"`, `training_admitted=false`.

## basis_mixed_forms

Group `basis_coefficients`. Solver output over one denominator; master coefficients want different forms.

Inspired by: 2201.04152 collect_by_basis_monomials_then_factor_coefficients; 2312.00641 ibp_relation_collect_factor_then_solve; 2312.10816 factor_collect_with_gcd_content_per_basis_element; 2403.07065 collect_by_basis_forms_with_factored_coefficients; 2410.18177 ibp_system_solve_and_collect; 2606.03619 basis_projection_linear_solve_backsubstitute; 2606.03619 large_mass_expansion_after_basis_collect.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `bee1df0a6c0a` | 232 → 61 → 59 → 53 | 3 | apart, merge_terms, factor | 197 | 61 | `(232 leaves) reduction output: master coefficients over one common denominator` |
| `bb0b99cd42d3` | 456 → 70 → 58 → 57 → 56 | 4 | collect, apart, apart, apart | 340 | 70 | `(456 leaves) reduction output: master coefficients over one common denominator` |
| `c16007cd6f22` | 459 → 64 → 63 → 65 → 67 → 67 → 65 → 197 → 151 → 120 → 81 → 58 → 56 | 12 | collect, collect, apart, factor_content, apart, factor, expand, merge_terms, merge_terms, factor, apart, factor_content | 342 | 64 | `(459 leaves) reduction output: master coefficients over one common denominator` |
| `606c281c18f3` | 467 → 71 → 68 → 68 → 61 → 60 → 58 | 6 | collect, collect, factor_content, apart, factor_content, factor | 352 | 71 | `(467 leaves) reduction output: master coefficients over one common denominator` |
| `bf3da1ae3e85` | 467 → 77 → 75 → 74 → 64 | 4 | collect, collect, apart, apart | 349 | 77 | `(467 leaves) reduction output: master coefficients over one common denominator` |
| `3ed9016bc7f7` | 479 → 76 → 74 → 73 → 62 | 4 | collect, collect, apart, apart | 357 | 76 | `(479 leaves) reduction output: master coefficients over one common denominator` |
| `f7472a73b249` | 479 → 75 → 62 → 61 | 3 | collect, apart, apart | 355 | 75 | `(479 leaves) reduction output: master coefficients over one common denominator` |
| `a9fb0ec4b18b` | 882 → 182 → 159 → 152 → 120 → 116 → 115 → 114 | 7 | apart, collect, merge_terms, factor, factor, apart, factor | 686 | 182 | `(882 leaves) reduction output: master coefficients over one common denominator` |
| `31da6869ce9f` | 935 → 230 → 166 → 107 → 89 | 4 | collect, collect, factor, apart | 732 | 112 | `(935 leaves) reduction output: master coefficients over one common denominator` |
| `29d174c13d86` | 1142 → 358 → 147 → 110 → 91 → 90 → 86 → 82 | 7 | collect, collect, factor, den, collect, factor, apart | 909 | 225 | `(1142 leaves) reduction output: master coefficients over one common denominator` |
| `d7a4ab03d5ed` | 1292 → 209 → 175 → 135 → 105 → 83 | 5 | apart, merge_terms, factor, factor, factor | 937 | 209 | `(1292 leaves) reduction output: master coefficients over one common denominator` |
| `401a793f3e0c` | 1313 → 125 → 115 → 113 → 133 → 112 → 107 → 105 → 99 | 8 | apart, factor, apart, merge_terms, den, collect, apart, factor | 1037 | 125 | `(1313 leaves) reduction output: master coefficients over one common denominator` |
| `6fa651b18d9f` | 1321 → 225 → 222 → 192 → 181 → 157 → 151 → 121 → 117 → 114 → 109 → 125 → 97 | 12 | apart, collect, merge_terms, num, merge_terms, num, factor, collect, num, factor, merge_terms, factor | 1062 | 160 | `(1321 leaves) reduction output: master coefficients over one common denominator` |
| `a190229d02a4` | 1364 → 384 → 133 → 129 → 130 → 131 → 152 → 123 → 114 → 110 → 93 → 91 | 11 | collect, collect, collect, cancel, factor_content, collect, factor, collect, factor, apart, apart | 1033 | 157 | `(1364 leaves) reduction output: master coefficients over one common denominator` |
| `81b9e9137dcf` | 1375 → 179 → 178 → 178 → 149 → 111 → 104 → 94 → 93 | 8 | apart, merge_terms, merge_terms, den, factor, factor, factor, factor | 1086 | 178 | `(1375 leaves) reduction output: master coefficients over one common denominator` |
| `2052ec4279a2` | 2532 → 193 → 173 → 165 → 160 → 156 → 156 → 153 → 152 → 152 → 153 → 128 → 126 | 12 | apart, factor, collect, factor, factor, collect, apart, factor_content, apart, merge_terms, factor, apart | 2094 | 193 | `(2532 leaves) reduction output: master coefficients over one common denominator` |
| `a99527e9edc4` | 2590 → 178 → 158 → 153 → 149 → 147 → 146 → 146 → 148 → 147 → 146 → 145 | 11 | apart, factor, factor, factor, collect, factor_content, factor, collect, factor, factor_content, collect | 2199 | 178 | `(2590 leaves) reduction output: master coefficients over one common denominator` |
| `85c1b76a4f5e` | 3155 → 309 → 251 → 221 → 192 → 165 → 138 → 117 → 114 → 112 | 9 | apart, factor, merge_terms, merge_terms, factor, factor, factor, apart, apart | 2654 | 309 | `(3155 leaves) reduction output: master coefficients over one common denominator` |
| `77475d14042b` | 3235 → 206 → 168 → 148 → 141 → 109 → 103 → 101 | 7 | apart, merge_terms, factor, merge_terms, factor, den, collect | 2742 | 206 | `(3235 leaves) reduction output: master coefficients over one common denominator` |
| `0bb343f2faa5` | 3323 → 193 → 173 → 168 → 164 → 162 → 161 | 6 | apart, factor, factor, factor, apart, apart | 2803 | 193 | `(3323 leaves) reduction output: master coefficients over one common denominator` |
| `38b0e2b50de0` | 3327 → 303 → 249 → 220 → 180 → 156 → 132 → 113 | 7 | apart, factor, merge_terms, factor, merge_terms, factor, factor | 2704 | 303 | `(3327 leaves) reduction output: master coefficients over one common denominator` |
| `fa28a4b0b14a` | 3335 → 296 → 232 → 174 → 129 → 124 → 121 → 119 → 118 | 8 | apart, merge_terms, factor, factor, factor, factor, num, apart | 2784 | 296 | `(3335 leaves) reduction output: master coefficients over one common denominator` |
| `d313e5dd2f90` | 3351 → 210 → 190 → 183 → 157 → 151 → 119 → 116 | 7 | apart, factor, merge_terms, factor, merge_terms, factor, apart | 2842 | 210 | `(3351 leaves) reduction output: master coefficients over one common denominator` |
| `d6091ffcfe8f` | 3403 → 203 → 175 → 155 → 141 → 121 → 113 → 112 → 111 | 8 | apart, merge_terms, factor, merge_terms, factor, factor, factor, factor | 2846 | 203 | `(3403 leaves) reduction output: master coefficients over one common denominator` |

## brion_cones

Group `residue_sums`. Vertex cone terms cancel pairwise to a lattice-point generating polynomial.

Inspired by: 2111.01102 laurent_character_cancel_then_expand; 2111.01102 localization_sum_over_fixed_points; 2111.01102 torus_specialisation_limit_then_factor.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `f10a56c274d8` | 62 → 29 → 27 | 2 | factor, collect | 29 | 29 | `x^3 / ((1 - y / x) * (1 - 1 / x)) + y^3 / ((1 - x / y) * (1 - 1 / y)) + 1 / ((1 - x) * (1 - y))` |
| `8e55c8ee0f26` | 66 → 35 → 29 | 2 | factor, collect | 35 | 35 | `x^6 / ((1 - y / x^2) * (1 - 1 / x^2)) + y^3 / ((1 - x^2 / y) * (1 - 1 / y)) + 1 / ((1 - x^2) * (1 - y))` |
| `956e5baa49db` | 66 → 17 → 16 | 2 | factor, collect | 17 | 17 | `x^4 / ((1 - y / x^2) * (1 - 1 / x^2)) + y^2 / ((1 - x^2 / y) * (1 - 1 / y)) + 1 / ((1 - x^2) * (1 - y))` |
| `bc3d84cb00db` | 66 → 17 → 16 | 2 | factor, collect | 17 | 17 | `x^6 / ((1 - y / x^3) * (1 - 1 / x^3)) + y^2 / ((1 - x^3 / y) * (1 - 1 / y)) + 1 / ((1 - x^3) * (1 - y))` |
| `fcc5c72d509d` | 66 → 35 → 29 | 2 | factor, collect | 35 | 35 | `x^9 / ((1 - y / x^3) * (1 - 1 / x^3)) + y^3 / ((1 - x^3 / y) * (1 - 1 / y)) + 1 / ((1 - x^3) * (1 - y))` |
| `4f72aa217302` | 79 → 47 → 30 → 26 → 25 → 23 → 28 → 24 → 10 | 8 | collect, apart, merge_terms, collect, collect, merge_terms, collect, merge_terms | 12 | 12 | `(79 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (1, 0), (2, 1), (0, 1)]` |
| `7eb5e65e66bd` | 81 → 11 → 10 | 2 | cancel, collect | 11 | 11 | `(81 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (1, 0), (1, 1), (0, 1)]` |
| `d7e90449b0a8` | 81 → 18 → 17 | 2 | factor, collect | 18 | 18 | `(81 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (2, 0), (2, 1), (0, 1)]` |
| `d5de29cbf773` | 83 → 26 → 24 | 2 | factor, collect | 26 | 26 | `(83 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (3, 0), (1, 2), (0, 2)]` |
| `11e7789f81e8` | 87 → 16 → 15 | 2 | factor, collect | 16 | 16 | `(87 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (1, 0), (2, 1), (0, 1)]` |
| `f18caa8cb377` | 87 → 16 → 15 | 2 | factor, collect | 16 | 16 | `(87 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (1, 0), (2, 1), (0, 1)]` |
| `03436223ae58` | 91 → 32 → 26 | 2 | factor, collect | 32 | 32 | `(91 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (3, 0), (1, 2), (0, 2)]` |
| `44824d1cd1f7` | 91 → 32 → 26 | 2 | factor, collect | 32 | 32 | `(91 leaves) Brion vertex-cone sum for a lattice polygon [(0, 0), (3, 0), (1, 2), (0, 2)]` |

## channel_partial_fractions

Group `pole_structures`. Channel decomposition: partial fractions in s and t, factored residues.

Inspired by: 2210.14916 channel_identity_check_via_factor; 2210.14916 cross_ratio_basis_change_and_channel_recombination; 2503.02079 partial_fractions_for_termwise_integration; 2512.23791 crossing_symmetry_check_with_spurious_pole.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `98ffe018fbb5` | 87 → 56 → 50 → 48 → 47 → 49 → 44 → 37 | 7 | apart, factor, factor, apart, merge_terms, apart, factor | 84 | 56 | `(87 leaves) tree amplitude over a common denominator` |
| `b8742689d501` | 88 → 38 → 35 → 33 → 32 | 4 | apart, apart, factor, apart | 87 | 38 | `(88 leaves) tree amplitude over a common denominator` |
| `1f843cc50ff6` | 90 → 45 → 43 → 42 → 43 → 38 → 37 | 6 | apart, apart, merge_terms, apart, factor, factor | 87 | 45 | `(90 leaves) tree amplitude over a common denominator` |
| `0246dfcc25c4` | 93 → 57 → 50 → 47 → 40 → 38 | 5 | apart, merge_terms, apart, factor, factor | 90 | 57 | `(93 leaves) tree amplitude over a common denominator` |
| `eeec068b69a0` | 95 → 72 → 61 → 54 → 52 → 52 → 46 → 52 → 47 → 40 | 9 | apart, merge_terms, factor, apart, apart, factor, merge_terms, apart, factor | 94 | 72 | `(95 leaves) tree amplitude over a common denominator` |
| `91c132ed17ed` | 97 → 62 → 55 → 49 → 48 → 52 → 47 → 40 | 7 | apart, factor, factor, apart, merge_terms, apart, factor | 94 | 62 | `(97 leaves) tree amplitude over a common denominator` |
| `a474ed74b6e3` | 97 → 65 → 58 → 51 → 48 → 50 → 45 → 40 | 7 | apart, factor, factor, apart, merge_terms, apart, factor | 96 | 65 | `(97 leaves) tree amplitude over a common denominator` |
| `206432965f64` | 99 → 64 → 57 → 51 → 49 → 48 → 52 → 46 → 52 → 46 → 39 | 10 | apart, factor, factor, apart, apart, apart, factor, merge_terms, apart, factor | 96 | 64 | `(99 leaves) tree amplitude over a common denominator` |
| `29387ba18faf` | 99 → 68 → 61 → 57 → 53 → 50 → 47 → 51 → 46 → 53 → 46 → 41 | 11 | apart, factor, factor, factor_content, apart, apart, apart, factor, apart, factor, factor_content | 98 | 68 | `(99 leaves) tree amplitude over a common denominator` |
| `6121704230f4` | 99 → 72 → 64 → 57 → 51 → 50 → 54 → 47 → 48 → 52 → 46 → 42 | 11 | apart, factor_content, factor, factor, apart, apart, factor, factor, apart, factor, factor_content | 98 | 72 | `(99 leaves) tree amplitude over a common denominator` |
| `b2e897c6b97a` | 99 → 71 → 64 → 57 → 51 → 49 → 57 → 52 → 45 → 44 → 51 → 42 → 35 | 12 | apart, factor, factor, factor_content, apart, merge_terms, apart, factor, factor_content, apart, factor_content, factor | 98 | 71 | `(99 leaves) tree amplitude over a common denominator` |
| `b99ec1076700` | 99 → 45 → 40 → 38 → 42 → 36 | 5 | apart, factor, apart, apart, factor | 98 | 45 | `(99 leaves) tree amplitude over a common denominator` |
| `c0fe1565c24f` | 99 → 72 → 62 → 55 → 49 → 48 → 47 | 6 | apart, factor_content, factor, factor, apart, apart | 98 | 72 | `(99 leaves) tree amplitude over a common denominator` |
| `ca234c172a11` | 99 → 59 → 53 → 51 → 50 → 52 → 44 → 38 | 7 | apart, factor, factor, apart, merge_terms, apart, factor | 98 | 59 | `(99 leaves) tree amplitude over a common denominator` |
| `eec98ec8aac5` | 99 → 46 → 39 → 37 → 43 → 41 → 34 | 6 | apart, factor, apart, merge_terms, apart, factor | 96 | 46 | `(99 leaves) tree amplitude over a common denominator` |
| `f3de50fa0c32` | 99 → 48 → 46 → 45 → 47 → 45 → 40 | 6 | apart, factor, apart, merge_terms, apart, factor | 96 | 48 | `(99 leaves) tree amplitude over a common denominator` |
| `0db894e96c55` | 101 → 64 → 57 → 50 → 49 → 53 → 49 → 42 | 7 | apart, factor, factor, apart, merge_terms, apart, factor | 100 | 64 | `(101 leaves) tree amplitude over a common denominator` |
| `bf4dbba06008` | 101 → 70 → 63 → 57 → 52 → 50 → 56 → 49 → 48 → 53 → 46 → 42 | 11 | apart, factor, factor, factor_content, apart, apart, factor, factor_content, apart, factor, factor_content | 100 | 70 | `(101 leaves) tree amplitude over a common denominator` |
| `d3b8e10f4ba3` | 101 → 67 → 60 → 54 → 50 → 43 → 46 → 39 | 7 | apart, factor, merge_terms, apart, factor, apart, factor | 100 | 67 | `(101 leaves) tree amplitude over a common denominator` |
| `e87ac5ea3f51` | 101 → 53 → 46 → 41 → 40 | 4 | apart, factor, factor, apart | 98 | 53 | `(101 leaves) tree amplitude over a common denominator` |
| `e446b04ffc1c` | 194 → 78 → 71 → 65 → 60 → 55 → 52 → 51 | 7 | apart, factor, merge_terms, apart, apart, factor, apart | 174 | 78 | `(194 leaves) tree amplitude over a common denominator` |
| `16792c00b653` | 209 → 63 → 56 → 52 → 50 → 48 → 53 → 46 → 51 → 44 → 43 | 10 | apart, factor, apart, apart, factor, merge_terms, apart, apart, factor, factor | 189 | 63 | `(209 leaves) tree amplitude over a common denominator` |
| `433131abb158` | 210 → 77 → 70 → 63 → 59 → 56 → 55 → 60 → 49 | 8 | apart, factor, factor, apart, apart, apart, merge_terms, apart | 191 | 77 | `(210 leaves) tree amplitude over a common denominator` |
| `2122f2a096e1` | 211 → 71 → 63 → 59 → 57 → 50 → 48 → 48 → 49 → 45 | 9 | apart, merge_terms, apart, apart, factor, factor, apart, merge_terms, apart | 191 | 71 | `(211 leaves) tree amplitude over a common denominator` |

## conformal_prefactor

Group `kinematic_structure`. Strip the prefactor and recognise the cross-ratio structure.

Inspired by: 2210.14916 conformal_prefactor_removal_and_gauge_fix_to_cross_ratio; 2210.14916 cross_ratio_basis_change_and_channel_recombination; 2508.18356 rational_parametrisation_change_of_cross_ratios.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `79fd5e09e7f2` | 865 → 175 → 157 → 152 → 151 | 4 | factor, collect, collect, collect | 175 | 175 | `(865 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `7a9cd64fc533` | 867 → 177 → 158 → 149 → 147 → 146 → 147 → 146 → 147 → 148 → 145 → 144 | 11 | factor, collect, collect, collect, collect, apart, apart, collect, factor_content, collect, factor | 177 | 177 | `(867 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `9d6f02c6ad81` | 867 → 65 → 63 → 62 | 3 | factor, collect, collect | 65 | 65 | `(867 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `b9e7ba68aa91` | 907 → 176 → 157 → 150 → 148 → 147 | 5 | factor, collect, collect, collect, apart | 176 | 176 | `(907 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `b1a0114f5712` | 909 → 177 → 158 → 149 → 146 → 144 | 5 | factor, collect, collect, collect, collect | 177 | 177 | `(909 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `949969d73347` | 911 → 188 → 159 → 139 → 90 → 84 → 74 → 66 → 63 | 8 | apart, collect, apart, merge_terms, factor, merge_terms, factor, collect | 179 | 179 | `(911 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `cda7c054ff8e` | 1725 → 358 → 280 → 235 → 191 → 163 → 140 → 136 → 132 → 129 → 129 → 128 | 11 | apart, factor, apart, factor, factor, merge_terms, factor, factor, collect, merge_terms, factor | 433 | 358 | `(1725 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `fdc063659ea6` | 1731 → 198 → 181 → 174 → 171 → 169 | 5 | factor, collect, collect, collect, collect | 198 | 198 | `(1731 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `3c0ded47e910` | 1735 → 363 → 285 → 239 → 195 → 169 → 147 → 141 → 137 → 134 | 9 | apart, factor, apart, factor, factor, merge_terms, factor, factor, collect | 443 | 363 | `(1735 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `3d3f3f697adc` | 1755 → 357 → 279 → 235 → 198 → 168 → 142 → 137 → 133 → 132 | 9 | apart, factor, factor, apart, merge_terms, factor, factor, factor, collect | 407 | 357 | `(1755 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `1281ef7b337f` | 1785 → 365 → 287 → 243 → 201 → 173 → 154 → 140 → 136 → 135 | 9 | apart, factor, factor, apart, factor, merge_terms, num, factor, collect | 437 | 365 | `(1785 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `6db8c0bab54c` | 1791 → 367 → 289 → 243 → 199 → 171 → 145 → 141 → 137 → 137 → 137 → 136 → 133 | 12 | apart, factor, apart, factor, merge_terms, factor, factor, factor, factor, collect, factor_content, collect | 443 | 367 | `(1791 leaves) four-point function with the conformal prefactor stripped from a combined form` |
| `589efc5da522` | 1809 → 352 → 274 → 230 → 187 → 159 → 136 → 131 → 127 → 125 → 123 | 10 | apart, factor, factor, apart, factor, merge_terms, factor, factor, merge_terms, collect | 438 | 352 | `(1809 leaves) four-point function with the conformal prefactor stripped from a combined form` |

## cramer_projection

Group `matrix_inverses`. Cramer quotient in a group-rank parameter: factor numerator and denominator, cancel.

Inspired by: 2312.10816 parametric_linear_system_solve_then_gauge_specialisation; 2604.18672 linear_relation_elimination_then_factor; 2606.03619 basis_projection_linear_solve_backsubstitute.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `f38d4fa0d735` | 35 → 30 → 69 → 56 → 45 → 49 → 31 → 28 | 7 | factor, expand, merge_terms, merge_terms, apart, merge_terms, factor | 29 | 29 | `(N^2 - 1) * (N^2 + (N^2 - 4) * (N^2 + 1) - 2) / ((N^2 + 1) * (N - 2) + 1)` |
| `19d2d9969962` | 40 → 26 → 22 | 2 | factor, factor | 23 | 23 | `(N^2 - 1) * (N * (N^2 - 4) + (N^2 - 3) * (N + 2)) / (N * (-N - 1) + (N - 1) * (N + 2))` |
| `5919e3c43433` | 46 → 37 → 31 | 2 | factor, factor | 32 | 32 | `(N^2 - 1) * (4 * N^2 - (N^2 - 4) * (-N - 2) - 4) / (8 * N^2 - (-N - 2) * (2 * N - 1) + 4)` |
| `51b4b173db9e` | 48 → 37 → 27 | 2 | factor, cancel | 29 | 28 | `(N^2 - 1) * (2 * N^2 - (N^2 - 2) * (2 - N) - 2) / (2 * N^2 - (-(N^2) - 1) * (2 - N) - 2)` |
| `9d27ce4320d7` | 74 → 53 → 42 | 2 | factor, factor | 43 | 43 | `(74 leaves) projection coefficient from a Cramer solve, times a normalisation` |
| `8aeb49f54d3e` | 85 → 47 → 43 → 46 → 56 → 57 → 42 | 6 | apart, factor_content, merge_terms, merge_terms, factor_content, apart | 45 | 45 | `(85 leaves) projection coefficient from a Cramer solve, times a normalisation` |
| `b2eefc693f44` | 92 → 59 → 36 | 2 | factor, factor | 37 | 37 | `(92 leaves) projection coefficient from a Cramer solve, times a normalisation` |
| `c562fcb55c4f` | 146 → 88 → 51 | 2 | factor, factor | 52 | 52 | `(146 leaves) projection coefficient from a Cramer solve, times a normalisation` |

## cross_ratio_reparametrised

Group `kinematic_structure`. After reparametrising the cross-ratio, recombine channels and cancel new spurious factors.

Inspired by: 2210.14916 conformal_prefactor_removal_and_gauge_fix_to_cross_ratio; 2210.14916 cross_ratio_basis_change_and_channel_recombination; 2508.18356 rational_parametrisation_change_of_cross_ratios.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `1f12577173d8` | 53 → 56 → 53 → 52 → 53 → 51 → 49 | 6 | apart, factor, merge_terms, merge_terms, merge_terms, factor | 53 | 52 | `(w^2 / (w + 1)^2 + 2) * ((w + 1)^2 / w^2 + (b + 2) / (w^2 / (w + 1)^2 - 2) + 1 / (1 - w^2 / (w + 1)^2))` |
| `395d31a21ab5` | 56 → 54 → 51 → 50 → 49 | 4 | apart, factor, merge_terms, merge_terms | 56 | 54 | `(w^2 / (w + 1)^2 + 1) * (3 * (w + 1)^2 / w^2 + (-3 * b - 3) / (w^2 / (w + 1)^2 - 3) + 1 / (1 - w^2 / (w + 1)^2))` |
| `3e68c6638bd2` | 56 → 54 → 53 → 52 → 51 | 4 | apart, factor, merge_terms, merge_terms | 56 | 54 | `(w^2 / (w + 1)^2 + 1) * (2 * (w + 1)^2 / w^2 + (2 - 3 * b) / (w^2 / (w + 1)^2 - 3) + 1 / (1 - w^2 / (w + 1)^2))` |
| `ca86fa95f8e4` | 56 → 52 → 51 → 50 → 49 | 4 | apart, factor, merge_terms, merge_terms | 56 | 52 | `(w^2 / (w + 1)^2 + 1) * (3 * (w + 1)^2 / w^2 + (-3 * b - 1) / (w^2 / (w + 1)^2 - 2) + 1 / (1 - w^2 / (w + 1)^2))` |
| `2e1808455fb8` | 57 → 54 → 51 → 50 → 49 | 4 | apart, factor, merge_terms, factor | 57 | 54 | `(w^2 / (w + 1)^2 + 1) * ((w + 1)^2 / w^2 + (2 * b + 2) / (w^2 / (w + 1)^2 - 3) + 3 / (1 - w^2 / (w + 1)^2))` |
| `7f994dad8bff` | 57 → 46 → 43 | 2 | apart, factor | 57 | 46 | `(w^2 / (w + 1)^2 + 1) * ((w + 1)^2 / w^2 + (-2 * b - 2) / (w^2 / (w + 1)^2 - 2) + 2 / (1 - w^2 / (w + 1)^2))` |
| `acb8a506c187` | 58 → 48 → 45 → 44 | 3 | apart, factor, merge_terms | 58 | 48 | `(w^2 / (w + 1)^2 + 1) * (2 * (w + 1)^2 / w^2 + (2 - b) / (w^2 / (w + 1)^2 - 2) + 2 / (1 - w^2 / (w + 1)^2))` |
| `bcc177a9c325` | 58 → 56 → 55 → 54 → 53 | 4 | apart, merge_terms, factor, merge_terms | 58 | 56 | `(w^2 / (w + 1)^2 + 1) * (3 * (w + 1)^2 / w^2 + (3 * b - 2) / (w^2 / (w + 1)^2 - 3) + 3 / (1 - w^2 / (w + 1)^2))` |
| `d31896d8b4c3` | 58 → 54 → 51 → 50 → 49 | 4 | apart, factor, merge_terms, merge_terms | 58 | 54 | `(w^2 / (w + 1)^2 + 1) * (2 * (w + 1)^2 / w^2 + (2 * b - 2) / (w^2 / (w + 1)^2 - 2) + 3 / (1 - w^2 / (w + 1)^2))` |
| `d35f1d29f7d1` | 58 → 48 → 47 → 46 | 3 | apart, factor, merge_terms | 58 | 48 | `(w^2 / (w + 1)^2 + 1) * (3 * (w + 1)^2 / w^2 + (2 * b - 1) / (w^2 / (w + 1)^2 - 2) + 2 / (1 - w^2 / (w + 1)^2))` |

## crossing_orbit

Group `kinematic_structure`. Crossing orbit sum: merge images pairwise and cancel spurious poles.

Inspired by: 2210.14916 channel_identity_check_via_factor; 2210.14916 cross_ratio_basis_change_and_channel_recombination; 2512.23791 crossing_symmetry_check_with_spurious_pole.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `17680d91bee7` | 29 → 16 → 15 | 2 | apart, merge_terms | 18 | 16 | `(z^2 + 2) / (z + 3) + ((1 - z)^2 + 2) / (3 - z)` |
| `a0f610be0c05` | 29 → 16 → 14 | 2 | apart, merge_terms | 21 | 16 | `(z^2 + 3) / (z + 2) + ((1 - z)^2 + 3) / (3 - z)` |
| `0b270bfa99c5` | 52 → 34 → 33 | 2 | apart, merge_terms | 43 | 34 | `(z^2 + 1) / (z + 3) + ((1 - z)^2 + 1) / (6 - z) + (z^2 / (z - 1)^2 + 1) / (z / (z - 1) + 5)` |
| `1615ebcbb309` | 52 → 34 → 33 | 2 | apart, merge_terms | 41 | 34 | `(z^2 + 1) / (z + 5) + ((1 - z)^2 + 1) / (3 - z) + (z^2 / (z - 1)^2 + 1) / (z / (z - 1) + 5)` |
| `54f091b824b8` | 52 → 34 → 33 | 2 | apart, merge_terms | 43 | 34 | `(z^2 + 2) / (z + 5) + ((1 - z)^2 + 2) / (4 - z) + (z^2 / (z - 1)^2 + 2) / (z / (z - 1) + 3)` |
| `9b52f0ba024d` | 52 → 34 → 32 → 31 | 3 | apart, merge_terms, merge_terms | 43 | 34 | `(z^2 + 2) / (z + 5) + ((1 - z)^2 + 2) / (6 - z) + (z^2 / (z - 1)^2 + 2) / (z / (z - 1) + 3)` |
| `c76b6a68f48e` | 52 → 34 → 33 | 2 | apart, merge_terms | 43 | 34 | `(z^2 + 3) / (z + 2) + ((1 - z)^2 + 3) / (4 - z) + (z^2 / (z - 1)^2 + 3) / (z / (z - 1) + 2)` |
| `2b18df9b46a4` | 65 → 48 → 48 → 44 | 3 | apart, merge_terms, num | 62 | 48 | `(65 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `5f363bbd02c6` | 65 → 48 → 46 → 46 → 42 | 4 | apart, merge_terms, merge_terms, num | 62 | 48 | `(65 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `b596005bf5b5` | 65 → 48 → 46 → 46 → 42 | 4 | apart, merge_terms, merge_terms, num | 62 | 48 | `(65 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `e1b7c4947569` | 65 → 48 → 48 → 44 | 3 | apart, merge_terms, num | 62 | 48 | `(65 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `2c5b3c8fa6fa` | 88 → 56 → 56 → 52 → 55 → 51 | 5 | apart, merge_terms, num, merge_terms, num | 63 | 56 | `(88 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `2ff9ee4dfd81` | 88 → 56 → 50 → 48 → 51 → 47 | 5 | apart, merge_terms, merge_terms, merge_terms, num | 63 | 56 | `(88 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `a65c8af3da8f` | 88 → 56 → 50 → 49 | 3 | apart, merge_terms, merge_terms | 63 | 56 | `(88 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `ab85f08ea51d` | 88 → 52 → 48 → 47 → 46 → 45 | 5 | apart, merge_terms, merge_terms, factor, merge_terms | 63 | 52 | `(88 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `61bed65d3365` | 109 → 62 → 56 → 52 → 51 | 4 | apart, factor_content, merge_terms, merge_terms | 63 | 62 | `(109 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `a622689c67aa` | 109 → 62 → 56 → 52 | 3 | apart, merge_terms, factor_content | 63 | 62 | `(109 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `cee6aa26f32f` | 109 → 58 → 52 → 48 | 3 | apart, merge_terms, merge_terms | 58 | 58 | `(109 leaves) sum over crossing images of a rational function of the cross-ratio` |
| `d600cb5fe103` | 109 → 62 → 54 → 54 → 50 | 4 | apart, merge_terms, merge_terms, num | 63 | 62 | `(109 leaves) sum over crossing images of a rational function of the cross-ratio` |

## degenerate_limit

Group `specialisation`. Difference variable makes the removable singularity explicit; factor and cancel.

Inspired by: 2111.01102 generic_one_parameter_subtorus_limit; 2507.18304 degenerate_limit_via_difference_variable.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `c22377d046e1` | 42 → 43 → 44 → 47 → 62 → 55 → 52 → 50 → 41 | 8 | factor, factor_content, collect, expand, merge_terms, collect, factor_content, merge_terms | 42 | 42 | `(((dl + m1) * (s + 1) + 3) / ((dl + m1)^2 + s + 2) - (m1 * (s - 1) + 2) / (m1^2 + s + 1)) / dl` |
| `5b49eb69d78f` | 44 → 42 → 41 | 2 | factor, apart | 44 | 42 | `(((dl + m1) * (s - 1) + 3) / ((dl + m1)^2 + s + 1) - (m1 * (-s - 3) + 3) / (m1^2 + s + 1)) / dl` |
| `81267a94be7c` | 46 → 44 → 43 | 2 | factor, apart | 46 | 44 | `(((dl + m1) * (2 - 3 * s) + 3) / ((dl + m1)^2 + s + 1) - (m1 * (1 - s) + 3) / (m1^2 + s + 2)) / dl` |
| `8e1893679238` | 46 → 45 → 44 | 2 | factor, collect | 46 | 45 | `(((dl + m1) * (1 - 2 * s) + 1) / ((dl + m1)^2 + s + 2) - (m1 * (-2 * s - 3) + 3) / (m1^2 + s + 1)) / dl` |
| `d6e7bb8b7bcc` | 46 → 45 → 44 | 2 | factor, factor | 46 | 45 | `(((dl + m1) * (-s - 1) + 2) / ((dl + m1)^2 + s + 2) - (m1 * (2 - 3 * s) + 3) / (m1^2 + s + 2)) / dl` |
| `e17489691bf9` | 46 → 44 → 43 | 2 | factor, collect | 46 | 44 | `(((dl + m1) * (3 * s + 1) + 3) / ((dl + m1)^2 + s + 2) - (m1 * (2 * s + 1) + 1) / (m1^2 + s + 2)) / dl` |

## discriminant_collapse

Group `kinematic_structure`. A derivative combination collapses to the discriminant; expand, factor, cancel.

Inspired by: 2406.15549 conjugate_root_symmetrisation; 2406.15549 discriminant_collapse_of_derivative_combination.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `6220cb54c4d9` | 73 → 39 → 38 | 2 | factor, apart | 39 | 39 | `(73 leaves) derivative combination whose x-dependence collapses to the discriminant` |
| `ed46fd0a6145` | 73 → 39 → 38 | 2 | factor, apart | 39 | 39 | `(73 leaves) derivative combination whose x-dependence collapses to the discriminant` |
| `027e36ec4334` | 77 → 47 → 33 | 2 | collect, cancel | 39 | 39 | `(77 leaves) derivative combination whose x-dependence collapses to the discriminant` |
| `0ae4dfad1574` | 77 → 39 → 38 → 36 | 3 | factor, apart, collect | 39 | 39 | `(77 leaves) derivative combination whose x-dependence collapses to the discriminant` |
| `bbbdc01da68b` | 77 → 39 → 38 | 2 | factor, apart | 39 | 39 | `(77 leaves) derivative combination whose x-dependence collapses to the discriminant` |

## eps_orders_mixed

Group `basis_coefficients`. Collect by order in ep, then simplify each order separately.

Inspired by: 2312.00641 collect_in_eps_to_check_canonical_form; 2410.18177 eps_expansion_collect_by_transcendental_letters; 2606.03619 dimension_pole_substitution_then_eps_series; 2606.03619 large_mass_expansion_after_basis_collect; 2606.17625 coefficient_split_on_log_letters.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `6c9c9d4d5272` | 94 → 56 → 49 → 43 → 42 → 41 | 5 | apart, merge_terms, factor, collect, factor_content | 71 | 56 | `(94 leaves) Laurent expansion in ep returned as a single quotient` |
| `1899072e39bb` | 107 → 54 → 50 → 37 | 3 | apart, merge_terms, factor | 78 | 54 | `(107 leaves) Laurent expansion in ep returned as a single quotient` |
| `e0dd81c37a1a` | 159 → 67 → 54 → 47 → 45 → 43 | 5 | apart, merge_terms, factor, apart, factor | 105 | 67 | `(159 leaves) Laurent expansion in ep returned as a single quotient` |
| `5e689b76a354` | 163 → 67 → 56 → 47 → 45 | 4 | apart, merge_terms, factor, apart | 118 | 67 | `(163 leaves) Laurent expansion in ep returned as a single quotient` |
| `69a361e7e17a` | 174 → 71 → 52 → 46 → 44 | 4 | apart, merge_terms, factor, apart | 130 | 71 | `(174 leaves) Laurent expansion in ep returned as a single quotient` |
| `d8a9a6c3fa75` | 183 → 67 → 58 → 47 → 45 → 42 | 5 | apart, merge_terms, factor, apart, factor_content | 127 | 67 | `(183 leaves) Laurent expansion in ep returned as a single quotient` |
| `9a01632a3b61` | 186 → 62 → 47 → 47 → 42 | 4 | apart, merge_terms, num, collect | 128 | 62 | `(186 leaves) Laurent expansion in ep returned as a single quotient` |
| `a7434992af29` | 186 → 71 → 58 → 49 → 47 | 4 | apart, merge_terms, factor, apart | 135 | 71 | `(186 leaves) Laurent expansion in ep returned as a single quotient` |
| `c6e557af0fe4` | 1029 → 140 → 106 → 99 → 98 → 98 → 92 → 90 | 7 | apart, merge_terms, den, apart, merge_terms, factor, apart | 795 | 140 | `(1029 leaves) Laurent expansion in ep returned as a single quotient` |
| `5a7d2533d450` | 1075 → 178 → 160 → 150 → 142 → 138 → 134 → 131 → 128 → 127 → 130 → 126 | 11 | apart, factor, factor, factor, collect, factor_content, factor, factor, factor, collect, factor | 776 | 178 | `(1075 leaves) Laurent expansion in ep returned as a single quotient` |
| `aa63eac97f74` | 1094 → 144 → 122 → 103 → 98 → 96 → 95 → 95 → 95 → 96 → 96 → 92 | 11 | apart, merge_terms, merge_terms, factor, factor, apart, factor, collect, apart, factor_content, cancel | 828 | 144 | `(1094 leaves) Laurent expansion in ep returned as a single quotient` |
| `f8a9e7ec98a7` | 1407 → 130 → 117 → 112 → 101 → 99 → 98 | 6 | apart, merge_terms, merge_terms, factor, den, collect | 1099 | 130 | `(1407 leaves) Laurent expansion in ep returned as a single quotient` |
| `318b0e1a8631` | 1435 → 140 → 120 → 107 → 98 → 96 → 94 → 92 | 7 | apart, merge_terms, merge_terms, factor, factor, apart, apart | 1106 | 140 | `(1435 leaves) Laurent expansion in ep returned as a single quotient` |
| `d2f08cdc975f` | 1473 → 146 → 130 → 117 → 106 → 102 → 102 → 102 → 101 | 8 | apart, merge_terms, merge_terms, factor, factor, apart, apart, factor_content | 1141 | 146 | `(1473 leaves) Laurent expansion in ep returned as a single quotient` |
| `38c3952f3f71` | 1475 → 146 → 134 → 123 → 110 → 104 → 102 → 100 | 7 | apart, merge_terms, merge_terms, factor, factor, apart, apart | 1147 | 146 | `(1475 leaves) Laurent expansion in ep returned as a single quotient` |
| `f3923b81b7ca` | 1478 → 131 → 116 → 107 → 106 → 102 → 101 | 6 | apart, merge_terms, factor, merge_terms, den, collect | 1149 | 131 | `(1478 leaves) Laurent expansion in ep returned as a single quotient` |
| `9ca70937d99d` | 1483 → 142 → 127 → 116 → 103 → 100 → 99 → 100 → 101 → 99 → 100 → 97 | 11 | apart, merge_terms, merge_terms, factor, factor, collect, apart, factor_content, factor, collect, factor | 1126 | 142 | `(1483 leaves) Laurent expansion in ep returned as a single quotient` |
| `69fd351f0c9c` | 1488 → 143 → 129 → 117 → 109 → 104 → 102 → 101 | 7 | apart, merge_terms, merge_terms, factor, factor, apart, factor | 1145 | 143 | `(1488 leaves) Laurent expansion in ep returned as a single quotient` |
| `f4fe98e1f71c` | 1490 → 143 → 125 → 115 → 105 → 100 → 99 → 98 | 7 | apart, merge_terms, merge_terms, factor, den, apart, factor | 1145 | 143 | `(1490 leaves) Laurent expansion in ep returned as a single quotient` |
| `db5b40b86cc2` | 1492 → 116 → 114 → 110 → 109 | 4 | apart, merge_terms, den, collect | 1145 | 116 | `(1492 leaves) Laurent expansion in ep returned as a single quotient` |
| `12b1ea3df71a` | 1505 → 134 → 121 → 117 → 114 → 111 → 102 → 101 | 7 | apart, merge_terms, factor, den, merge_terms, den, collect | 1167 | 134 | `(1505 leaves) Laurent expansion in ep returned as a single quotient` |
| `418d3dceacfd` | 1505 → 138 → 127 → 117 → 112 → 105 → 104 | 6 | apart, merge_terms, den, merge_terms, factor, apart | 1168 | 138 | `(1505 leaves) Laurent expansion in ep returned as a single quotient` |
| `0a1e453fc1f8` | 1508 → 188 → 154 → 146 → 113 → 105 | 5 | apart, merge_terms, factor, merge_terms, factor | 1149 | 148 | `(1508 leaves) Laurent expansion in ep returned as a single quotient` |

## graded_scaling_split

Group `basis_coefficients`. Homogeneous components separated by a scaling variable, each factored.

Inspired by: 2503.16599 homogeneous_degree_split_via_scaling; 2510.12879 auxiliary_scaling_parameter_truncated_series; 2510.12879 graded_component_extraction_solve_integrate.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `1b928f513164` | 76 → 36 → 29 | 2 | factor, collect | 36 | 36 | `(76 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `8040fc60c5bb` | 76 → 35 → 33 | 2 | collect, factor_content | 61 | 35 | `(76 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `669be7b2e7bb` | 137 → 46 → 52 → 66 → 70 → 66 → 44 | 6 | collect, cancel, cancel, collect, factor_content, collect | 126 | 46 | `(137 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `986336c2e282` | 143 → 36 → 35 | 2 | collect, factor_content | 110 | 36 | `(143 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `7db21121f603` | 145 → 48 → 46 | 2 | collect, factor_content | 66 | 48 | `(145 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `6e251869049c` | 147 → 50 → 60 → 68 → 66 → 70 → 62 → 76 → 74 → 48 | 9 | collect, collect, collect, factor_content, cancel, factor, cancel, factor_content, collect | 87 | 50 | `(147 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `4c86b470e265` | 149 → 53 → 51 | 2 | collect, factor_content | 134 | 53 | `(149 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `fe31951ae364` | 191 → 39 → 38 | 2 | collect, factor_content | 77 | 39 | `(191 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `5cfdca602d7d` | 199 → 45 → 44 | 2 | collect, factor_content | 156 | 45 | `(199 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `6c2e6a7edb46` | 211 → 41 → 40 | 2 | collect, factor_content | 84 | 41 | `(211 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `63aa996da3c5` | 216 → 41 → 40 | 2 | collect, factor_content | 99 | 41 | `(216 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `639af0455f5b` | 217 → 41 → 40 | 2 | collect, factor_content | 168 | 41 | `(217 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `50b6c41b40d3` | 219 → 42 → 41 | 2 | collect, factor_content | 90 | 42 | `(219 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `7493262c0e22` | 219 → 43 → 42 | 2 | collect, factor_content | 107 | 43 | `(219 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `b58e91ecbc22` | 219 → 45 → 44 | 2 | collect, factor_content | 172 | 45 | `(219 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `8cbce1637da1` | 248 → 53 → 52 → 73 → 48 | 4 | collect, factor_content, merge_terms, collect | 203 | 53 | `(248 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `a2520f22eb62` | 324 → 65 → 70 → 59 → 57 | 4 | collect, merge_terms, collect, factor_content | 293 | 65 | `(324 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `5f1d6297d060` | 376 → 65 → 64 | 2 | collect, factor_content | 327 | 65 | `(376 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `f5abf9410498` | 397 → 59 → 65 → 79 → 79 → 103 → 74 → 68 → 67 → 135 → 54 | 10 | collect, cancel, cancel, factor_content, num, collect, factor, factor_content, merge_terms, collect | 348 | 59 | `(397 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `47e0ff1c6c48` | 398 → 64 → 63 | 2 | collect, factor_content | 349 | 64 | `(398 leaves) scaling variable inserted to separate homogeneous components, combined form` |
| `88051c1010a9` | 734 → 65 → 64 | 2 | collect, factor_content | 638 | 65 | `(734 leaves) scaling variable inserted to separate homogeneous components, combined form` |

## gram_inverse_contraction

Group `matrix_inverses`. Gram inverse contraction collapses after the determinant cancels.

Inspired by: 2406.15549 gram_inverse_bilinear_then_cancel; 2406.15549 inverse_matrix_component_ratio_check; 2406.15549 normalised_gram_determinant_in_cross_ratios.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `30975a5c026a` | 137 → 67 → 56 → 52 | 3 | apart, factor, collect | 57 | 57 | `(137 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `fd5eb7a5f6ae` | 147 → 51 → 44 → 43 | 3 | apart, factor, collect | 49 | 49 | `(147 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `7e27844c5875` | 149 → 52 → 51 | 2 | factor, collect | 52 | 52 | `(149 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `ebb1dc6582f6` | 149 → 53 → 52 | 2 | factor, collect | 53 | 53 | `(149 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `6af6b55d1af1` | 151 → 55 → 47 | 2 | factor, collect | 55 | 55 | `(151 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `e8e403aee932` | 153 → 47 → 46 | 2 | factor, collect | 47 | 47 | `(153 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `6ed462e1534f` | 154 → 58 → 57 | 2 | factor, collect | 58 | 58 | `(154 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `efd9d082e6d8` | 163 → 57 → 56 → 55 | 3 | factor, apart, collect | 57 | 57 | `(163 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `40b17f99b240` | 166 → 71 → 58 → 57 | 3 | apart, factor, collect | 59 | 59 | `(166 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `8868a93764a3` | 168 → 60 → 58 | 2 | factor, collect | 60 | 60 | `(168 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `03ebf7e2fb7c` | 173 → 58 → 57 | 2 | factor, collect | 58 | 58 | `(173 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `fed6934916ab` | 174 → 55 → 54 | 2 | factor, collect | 55 | 55 | `(174 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `f417a9a79b27` | 175 → 65 → 57 → 56 | 3 | apart, factor, collect | 62 | 62 | `(175 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `fe5b0194f314` | 1283 → 168 → 159 | 2 | apart, collect | 191 | 168 | `(1283 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `4edbd656395a` | 1481 → 177 → 168 | 2 | apart, collect | 186 | 177 | `(1481 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `0b57a49ef95c` | 1485 → 177 → 168 → 167 → 158 | 4 | factor, collect, apart, collect | 177 | 171 | `(1485 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `23b176038184` | 1506 → 187 → 178 → 169 | 3 | factor, collect, collect | 187 | 179 | `(1506 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `09ff80255fb4` | 1539 → 168 → 157 → 148 → 146 | 4 | apart, collect, collect, factor_content | 180 | 168 | `(1539 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `d7616d1ba1cc` | 1569 → 179 → 170 → 161 | 3 | factor, collect, collect | 179 | 177 | `(1569 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `e16123c3b859` | 1633 → 177 → 168 | 2 | apart, collect | 189 | 177 | `(1633 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `cc1f2b84c4db` | 1661 → 179 → 170 → 161 → 160 | 4 | factor, collect, collect, collect | 179 | 175 | `(1661 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `a2a3d846baab` | 1677 → 169 → 160 → 157 → 156 | 4 | apart, collect, collect, collect | 185 | 169 | `(1677 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |
| `458f835601cb` | 1729 → 182 → 173 → 171 | 3 | apart, collect, collect | 191 | 182 | `(1729 leaves) symmetric kinematic Gram matrix, adjugate inverse, contraction` |

## hilbert_fractions

Group `residue_sums`. Combine fractions over cyclotomic-type denominators and cancel common factors.

Inspired by: 2111.01102 plethystic_exponential_series_coefficient_check; 2211.05759 hilbert_series_canonical_denominator_factor_out; 2404.03456 intersection_numbers_from_rational_generating_function; 2404.12422 intersection_numbers_from_rational_generating_function.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `eee8a583c846` | 23 → 21 → 19 | 2 | cancel, cancel | 22 | 21 | `2 * t^2 / ((1 - t^4) * (1 - t^3))` |
| `386995486730` | 40 → 30 → 26 | 2 | apart, factor_content | 31 | 30 | `-t / ((1 - t^2) * (1 - t)) - 1 / ((1 - t^4) * (1 - t^2))` |
| `93b0962587da` | 40 → 39 → 36 → 35 → 32 | 4 | cancel, cancel, factor, cancel | 40 | 37 | `t^2 / ((1 - t^3) * (1 - t)) + 1 / ((1 - t^4) * (1 - t^2))` |
| `99f7032724de` | 44 → 41 → 39 → 38 → 35 → 34 | 5 | cancel, factor_content, cancel, factor, cancel | 40 | 40 | `t^3 / ((1 - t^3) * (1 - t)) - t^3 / ((1 - t^4) * (1 - t^2))` |
| `0a54ae43cbc3` | 49 → 21 → 38 → 25 → 20 | 4 | factor, apart, merge_terms, factor | 21 | 21 | `t / (1 - t)^2 - t^3 / ((1 - t^2) * (1 - t)) + 1 / (1 - t^2)^2 - 1 / (1 - t)^2` |
| `78644d666467` | 52 → 42 → 40 → 39 → 36 | 4 | merge_terms, factor, cancel, factor | 42 | 40 | `t^3 / (1 - t^2)^2 + t^2 / ((1 - t^3) * (1 - t)) - 1 / ((1 - t^2) * (1 - t))` |
| `2b2182ca4760` | 55 → 50 → 33 → 31 | 3 | factor_content, merge_terms, factor_content | 35 | 35 | `t^3 / ((1 - t^4) * (1 - t)) - t^2 / ((1 - t^3) * (1 - t)) + t^2 / (1 - t^2)^2` |
| `25fd2f2e8e27` | 57 → 44 → 41 → 39 → 38 | 4 | merge_terms, num, factor_content, factor_content | 50 | 44 | `t^3 / ((1 - t^4) * (1 - t)) + t^3 / (1 - t^2)^2 - t^2 / ((1 - t^3) * (1 - t^2))` |
| `e5b1c7cc84e1` | 65 → 52 → 49 → 46 → 45 | 4 | merge_terms, factor, cancel, cancel | 52 | 51 | `-(t^3) / ((1 - t^4) * (1 - t^2)) - t^2 / ((1 - t^3) * (1 - t^2)) - 1 / ((1 - t^4) * (1 - t))` |
| `1c4bed8d969e` | 66 → 39 → 37 → 36 → 33 | 4 | merge_terms, factor_content, cancel, factor | 54 | 39 | `t^2 / ((1 - t^3) * (1 - t)) - t / ((1 - t^4) * (1 - t)) + 1 / ((1 - t^4) * (1 - t)) + 1 / (1 - t^2)^2` |
| `a6e071bb83d3` | 76 → 36 → 28 → 63 → 32 → 31 → 27 | 6 | factor, cancel, expand, merge_terms, factor_content, cancel | 28 | 28 | `t^2 / ((1 - t^4) * (1 - t^3)) + t / ((1 - t^4) * (1 - t)) + 1 / ((1 - t^4) * (1 - t)) - 1 / ((1 - t^2) * (1 - t))` |
| `0d19242992c4` | 85 → 41 → 40 → 41 → 41 → 32 | 5 | merge_terms, cancel, factor, factor_content, cancel | 33 | 33 | `t^2 / ((1 - t^3) * (1 - t^2)) - t^3 / ((1 - t^3) * (1 - t^2)) - t^2 / ((1 - t^3) * (1 - t)) + t / ((1 - t^4) * (1 - t))` |
| `f98e8be47197` | 86 → 53 → 47 → 46 → 49 → 44 → 42 → 46 → 41 → 38 → 37 | 10 | apart, factor_content, merge_terms, merge_terms, factor, factor_content, apart, merge_terms, merge_terms, num | 45 | 43 | `t / ((1 - t^4) * (1 - t^3)) - t^3 / ((1 - t^4) * (1 - t)) - t^2 / ((1 - t^3) * (1 - t^2)) - t^2 / ((1 - t^2) * (1 - t))` |

## ibp_solve_master

Group `basis_coefficients`. Solved relation: collect by integrals and simplify each coefficient after dividing by the pivot.

Inspired by: 2312.00641 ibp_relation_collect_factor_then_solve; 2312.00641 triangular_solve_and_chained_backsubstitution; 2410.18177 ibp_system_solve_and_collect; 2410.18177 recursive_reduction_with_simplification_policy.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `3edd3ace0c52` | 40 → 51 → 45 → 44 → 47 → 46 → 38 | 6 | collect, apart, factor_content, collect, factor_content, collect | 40 | 39 | `-(i1 * s * (d - 4) + i2 * (-d - 2) / ((d - 6) * (s + t))) / ((d - 2) * (2 * s + 3 * t))` |
| `51bd9e55c5b0` | 47 → 48 → 51 → 50 → 49 → 44 | 5 | collect, den, apart, collect, factor_content | 47 | 47 | `-(i3 * (d - 5) * (t - 2 * s) + i2 * (3 * d - s + 3) / ((d - 6) * (s + 2 * t))) / ((d - 2) * (t - 2 * s))` |
| `464389743197` | 49 → 45 → 43 | 2 | collect, factor_content | 49 | 45 | `-(i1 * (d - 3) * (-3 * s - 3 * t) + i2 * (3 * s - d - 1) / ((d - 5) * (s + 2 * t))) / ((d - 5) * (t - 2 * s))` |
| `fbde84fece6f` | 63 → 60 → 58 | 2 | factor, factor | 63 | 60 | `(63 leaves) IBP-like relation solved for one integral in terms of the others` |
| `fef3157c6915` | 67 → 64 → 67 → 66 → 63 → 62 | 5 | factor, den, collect, factor_content, factor_content | 67 | 64 | `(67 leaves) IBP-like relation solved for one integral in terms of the others` |
| `2cb099535b2e` | 114 → 32 → 30 | 2 | factor, collect | 32 | 32 | `(114 leaves) IBP-like relation solved for one integral in terms of the others` |
| `8f8ba1d7fdcc` | 119 → 58 → 56 | 2 | collect, factor_content | 94 | 58 | `(119 leaves) IBP-like relation solved for one integral in terms of the others` |
| `d2ce8670e88c` | 120 → 57 → 53 | 2 | collect, factor_content | 99 | 57 | `(120 leaves) IBP-like relation solved for one integral in terms of the others` |
| `e150b836e777` | 129 → 49 → 47 → 46 → 45 | 4 | collect, apart, apart, factor_content | 98 | 49 | `(129 leaves) IBP-like relation solved for one integral in terms of the others` |
| `1894504d48d0` | 133 → 86 → 55 → 54 | 3 | collect, factor, factor_content | 101 | 61 | `(133 leaves) IBP-like relation solved for one integral in terms of the others` |
| `cabf9fdb1e54` | 133 → 59 → 57 | 2 | collect, apart | 99 | 59 | `(133 leaves) IBP-like relation solved for one integral in terms of the others` |
| `2c95fcec8762` | 138 → 52 → 51 | 2 | collect, factor_content | 93 | 52 | `(138 leaves) IBP-like relation solved for one integral in terms of the others` |
| `52db363067ce` | 139 → 60 → 58 | 2 | collect, apart | 107 | 60 | `(139 leaves) IBP-like relation solved for one integral in terms of the others` |
| `9f8df523a59d` | 182 → 93 → 73 → 80 → 78 → 77 → 72 | 6 | collect, collect, num, collect, factor_content, collect | 131 | 93 | `(182 leaves) IBP-like relation solved for one integral in terms of the others` |
| `513a0d261dde` | 220 → 80 → 71 → 61 | 3 | collect, collect, factor | 116 | 74 | `(220 leaves) IBP-like relation solved for one integral in terms of the others` |
| `30b8fd55eec9` | 332 → 101 → 72 → 73 → 69 → 72 → 71 → 68 → 69 → 67 → 54 | 10 | collect, collect, collect, factor_content, den, collect, factor_content, merge_terms, factor_content, collect | 239 | 87 | `(332 leaves) IBP-like relation solved for one integral in terms of the others` |
| `3270af1cde5c` | 333 → 113 → 86 | 2 | collect, collect | 251 | 113 | `(333 leaves) IBP-like relation solved for one integral in terms of the others` |
| `441e1a7b3d06` | 334 → 119 → 105 → 91 → 86 → 83 → 82 → 86 → 76 → 81 → 72 | 10 | apart, factor, factor, apart, merge_terms, apart, merge_terms, factor_content, merge_terms, factor | 273 | 119 | `(334 leaves) IBP-like relation solved for one integral in terms of the others` |
| `539e2f332f29` | 340 → 84 → 75 → 73 → 73 → 79 → 77 → 79 → 74 → 72 | 9 | collect, collect, apart, factor_content, collect, collect, factor_content, collect, factor_content | 145 | 84 | `(340 leaves) IBP-like relation solved for one integral in terms of the others` |
| `78e1b804cea2` | 369 → 101 → 102 → 73 → 76 → 74 → 73 → 70 | 7 | collect, collect, factor, cancel, collect, cancel, factor | 146 | 74 | `(369 leaves) IBP-like relation solved for one integral in terms of the others` |

## jacobian_parametrisation

Group `matrix_inverses`. Jacobian of a rational chart change: factor numerator and cancel.

Inspired by: 2312.17745 plucker_minor_chart_change_with_jacobian; 2403.07051 jacobian_determinant_of_parametrisation_factor; 2412.08411 metric_inverse_and_jacobian_coordinate_change; 2501.17231 jacobian_of_rational_parameter_map.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `136f9e397263` | 66 → 47 → 37 → 36 | 3 | factor, collect, collect | 47 | 47 | `(66 leaves) Jacobian determinant of a rational parametrisation` |
| `3c7b6de9652a` | 66 → 49 → 39 → 38 | 3 | factor, collect, collect | 49 | 49 | `(66 leaves) Jacobian determinant of a rational parametrisation` |
| `64a16a140edb` | 66 → 24 → 23 | 2 | factor, collect | 24 | 24 | `(66 leaves) Jacobian determinant of a rational parametrisation` |
| `d8b0976f4300` | 66 → 49 → 39 → 38 | 3 | factor, collect, collect | 49 | 49 | `(66 leaves) Jacobian determinant of a rational parametrisation` |
| `0df9a5567374` | 70 → 51 → 38 → 37 | 3 | factor, collect, collect | 51 | 51 | `(70 leaves) Jacobian determinant of a rational parametrisation` |
| `b14bc3b78177` | 70 → 51 → 40 → 39 | 3 | factor, collect, collect | 51 | 51 | `(70 leaves) Jacobian determinant of a rational parametrisation` |
| `b584f2121467` | 70 → 26 → 25 | 2 | factor, collect | 26 | 26 | `(70 leaves) Jacobian determinant of a rational parametrisation` |
| `fdf6087b983a` | 70 → 26 → 25 | 2 | factor, collect | 26 | 26 | `(70 leaves) Jacobian determinant of a rational parametrisation` |
| `b465ba7dd708` | 81 → 58 → 44 → 49 → 48 → 47 → 43 | 6 | factor, collect, num, collect, factor_content, collect | 58 | 58 | `(81 leaves) Jacobian determinant of a rational parametrisation` |
| `19610625a463` | 91 → 70 → 63 | 2 | den, collect | 71 | 70 | `(91 leaves) Jacobian determinant of a rational parametrisation` |
| `5882934c4cf0` | 93 → 66 → 56 | 2 | den, collect | 67 | 66 | `(93 leaves) Jacobian determinant of a rational parametrisation` |
| `6b862b2abc56` | 99 → 32 → 31 | 2 | factor, collect | 32 | 32 | `(99 leaves) Jacobian determinant of a rational parametrisation` |
| `8036d600b68b` | 99 → 58 → 45 → 43 | 3 | factor, collect, collect | 58 | 58 | `(99 leaves) Jacobian determinant of a rational parametrisation` |
| `8255d0851f49` | 99 → 68 → 52 → 53 → 55 → 54 → 51 | 6 | factor, collect, num, collect, factor_content, collect | 68 | 68 | `(99 leaves) Jacobian determinant of a rational parametrisation` |
| `ab46949868d2` | 99 → 66 → 52 → 49 | 3 | den, collect, factor_content | 68 | 66 | `(99 leaves) Jacobian determinant of a rational parametrisation` |
| `a4078210206a` | 103 → 38 → 35 | 2 | factor, factor_content | 38 | 38 | `(103 leaves) Jacobian determinant of a rational parametrisation` |
| `24547729ffbe` | 105 → 88 → 82 → 69 → 67 → 66 → 67 → 69 → 71 → 69 → 68 → 64 | 11 | factor, den, factor, collect, collect, num, factor_content, factor, collect, collect, factor_content | 74 | 74 | `(105 leaves) Jacobian determinant of a rational parametrisation` |
| `0ea6941f5644` | 109 → 70 → 45 | 2 | factor, collect | 70 | 70 | `(109 leaves) Jacobian determinant of a rational parametrisation` |
| `d1b6905c8dc4` | 109 → 41 → 36 | 2 | factor, factor_content | 41 | 41 | `(109 leaves) Jacobian determinant of a rational parametrisation` |

## leading_cancellation

Group `kinematic_structure`. Leading orders cancel only after combining; factor the surviving numerator.

Inspired by: 2406.15549 leading_coefficient_limit_at_infinity; 2509.09765 semiclassical_large_parameter_leading_coefficient; 2512.23791 leading_laurent_term_after_large_cancellation.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `b03d1bb5f73a` | 34 → 27 → 28 → 27 → 32 → 30 → 26 | 6 | apart, merge_terms, merge_terms, collect, apart, merge_terms | 34 | 27 | `x - (a * x^2 + x^3) / (x^2 + 3) + (a * x + x^2 + 3) / (x + 2)` |
| `1ec469134d8c` | 35 → 31 → 31 → 30 | 3 | apart, merge_terms, collect | 35 | 31 | `x - (2 * a * x^2 + x^3) / (x^2 + 1) + (a * x + x^2 + 3) / (x + 2)` |
| `4420a2b8e7b0` | 35 → 31 → 31 → 30 | 3 | apart, merge_terms, collect | 35 | 31 | `x - (2 * a * x^2 + x^3) / (x^2 + 1) + (a * x + x^2 + 1) / (x + 2)` |
| `6595cee7ddec` | 35 → 33 → 30 → 31 → 29 | 4 | merge_terms, factor, apart, merge_terms | 35 | 32 | `x - (2 * a * x^2 + x^3) / (x^2 + 2) + (a * x + x^2 + 1) / (x + 3)` |
| `68dd8cf1e3a5` | 45 → 37 → 38 → 37 → 42 → 40 → 36 | 6 | apart, merge_terms, merge_terms, collect, apart, merge_terms | 45 | 37 | `(a + x) * (x - (a * x^2 + x^3) / (x^2 + 1) + (a * x + x^2 + 1) / (x + 3)) / (x - a)` |
| `69814a9e0684` | 45 → 38 → 39 → 38 → 43 → 41 → 37 | 6 | apart, merge_terms, merge_terms, collect, apart, merge_terms | 45 | 38 | `(a + x) * (x - (a * x^2 + x^3) / (x^2 + 3) + (a * x + x^2 + 2) / (x + 3)) / (x - a)` |
| `3ec02dddcdc8` | 46 → 41 → 41 → 40 | 3 | apart, factor_content, factor | 46 | 41 | `(a + x) * (x - (2 * a * x^2 + x^3) / (x^2 + 3) + (a * x + x^2 + 1) / (x + 1)) / (x - a)` |
| `5be41aee4d61` | 46 → 44 → 41 → 42 → 40 | 4 | merge_terms, factor, apart, merge_terms | 46 | 43 | `(a + x) * (x - (2 * a * x^2 + x^3) / (x^2 + 2) + (a * x + x^2 + 3) / (x + 2)) / (x - a)` |
| `cdeef4bc4513` | 46 → 42 → 42 → 41 | 3 | apart, merge_terms, collect | 46 | 42 | `(a + x) * (x - (2 * a * x^2 + x^3) / (x^2 + 1) + (a * x + x^2 + 2) / (x + 3)) / (x - a)` |
| `de38f01ac61b` | 46 → 44 → 41 → 40 | 3 | merge_terms, factor, apart | 46 | 41 | `(a + x) * (x - (2 * a * x^2 + x^3) / (x^2 + 2) + (a * x + x^2 + 3) / (x + 3)) / (x - a)` |

## log_derivative

Group `series_coefficients`. Logarithmic derivative: factor and split into per-factor terms.

Inspired by: 2312.11604 log_derivative_combination_then_rescale; 2404.12422 frobenius_log_derivative_of_factorial_ratio; 2503.16599 log_derivative_series_collect.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `dd6a30a63f8e` | 31 → 22 → 35 → 30 → 28 → 31 → 19 | 6 | factor, expand, merge_terms, factor, factor_content, apart | 22 | 20 | `(5 * x^4 + 4 * x^3 + 12 * x^2) / (x^5 + x^4 + 4 * x^3)` |
| `2d3649409c7c` | 56 → 30 → 24 | 2 | apart, merge_terms | 26 | 25 | `(7 * x^6 + 18 * x^5 + 5 * x^4 + 4 * x^3 + 21 * x^2 + 2 * x) / (x^7 + 3 * x^6 + x^5 + x^4 + 7 * x^3 + x^2 + 4)` |
| `5f4871421cac` | 56 → 27 → 25 | 2 | apart, merge_terms | 31 | 27 | `(6 * x^5 - 25 * x^4 + 32 * x^3 - 30 * x^2 + 34 * x - 17) / (x^6 - 5 * x^5 + 8 * x^4 - 10 * x^3 + 17 * x^2 - 17 * x + 6)` |
| `947bf37786c5` | 63 → 30 → 24 → 23 | 3 | apart, merge_terms, num | 25 | 24 | `(63 leaves) logarithmic derivative of an expanded product` |
| `f460a5e89165` | 73 → 37 → 40 → 46 → 43 → 46 → 35 | 6 | apart, merge_terms, merge_terms, factor, factor_content, apart | 49 | 37 | `(73 leaves) logarithmic derivative of an expanded product` |
| `23b376f0556c` | 76 → 42 → 40 | 2 | apart, merge_terms | 54 | 42 | `(76 leaves) logarithmic derivative of an expanded product` |
| `6844f2658beb` | 101 → 31 → 36 → 35 → 37 → 37 → 40 → 29 | 7 | apart, merge_terms, factor, merge_terms, num, factor_content, apart | 48 | 31 | `(101 leaves) logarithmic derivative of an expanded product` |
| `a1ef41cc6dd4` | 116 → 40 → 36 | 2 | apart, merge_terms | 54 | 40 | `(116 leaves) logarithmic derivative of an expanded product` |

## marker_fields

Group `basis_coefficients`. Isolate marker-field coefficients and simplify each one.

Inspired by: 2107.03401 collect_on_marker_fields_then_isolate_by_zeroing; 2201.04152 collect_by_basis_monomials_then_factor_coefficients; 2312.10816 collect_on_structural_markers_with_factor; 2405.00771 rule_rewrite_then_collect_function_basis.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `82d6eec2dcaa` | 74 → 43 → 43 → 43 → 42 | 4 | collect, factor_content, num, collect | 69 | 43 | `(74 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `3ff67bff8938` | 116 → 45 → 44 | 2 | collect, apart | 97 | 45 | `(116 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `8ea738573763` | 118 → 49 → 47 → 47 → 45 | 4 | collect, apart, factor_content, apart | 100 | 49 | `(118 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `5e1f6d31e8ac` | 133 → 51 → 50 | 2 | collect, apart | 118 | 51 | `(133 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `3e785ff3adb2` | 159 → 45 → 45 → 44 | 3 | collect, num, collect | 134 | 45 | `(159 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `0d638c4ed753` | 164 → 45 → 45 → 44 | 3 | collect, apart, factor_content | 118 | 45 | `(164 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `67133ed4ca71` | 194 → 85 → 51 | 2 | collect, collect | 170 | 85 | `(194 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `8376286f4223` | 227 → 86 → 55 | 2 | collect, collect | 186 | 86 | `(227 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `1d07b0ddd9d8` | 255 → 101 → 111 → 61 | 3 | collect, den, collect | 217 | 89 | `(255 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `d1387455dac7` | 336 → 84 → 50 | 2 | collect, collect | 278 | 84 | `(336 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `64dabc9b8344` | 382 → 86 → 57 → 56 | 3 | collect, collect, apart | 322 | 86 | `(382 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `7bbfefa3de0b` | 1986 → 82 → 77 → 76 → 72 | 4 | collect, collect, apart, collect | 218 | 82 | `(1986 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `8fdd4bfbe59c` | 4188 → 121 → 91 → 88 → 74 → 71 → 70 | 6 | collect, collect, apart, collect, apart, apart | 320 | 121 | `(4188 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `920c5921469d` | 4415 → 94 → 78 → 79 → 75 → 73 | 5 | collect, collect, factor_content, collect, apart | 243 | 94 | `(4415 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `b8b5076ceb7e` | 4778 → 132 → 71 → 70 | 3 | collect, collect, apart | 348 | 132 | `(4778 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `b2341cf08e2d` | 4890 → 126 → 79 → 80 → 73 | 4 | collect, collect, factor_content, collect | 356 | 126 | `(4890 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `ec96b0c48e3f` | 5433 → 126 → 114 → 101 → 99 → 97 → 97 → 97 → 93 → 78 | 9 | apart, merge_terms, factor, factor, collect, collect, collect, merge_terms, factor | 372 | 126 | `(5433 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `aaa6c4ab979a` | 5647 → 145 → 92 → 89 → 88 → 76 → 75 | 6 | collect, collect, apart, apart, collect, apart | 397 | 145 | `(5647 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `678fb5927874` | 8851 → 153 → 112 → 78 | 3 | collect, collect, collect | 542 | 153 | `(8851 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `8cb775d05b52` | 12083 → 180 → 164 → 152 → 142 → 140 → 138 → 137 → 132 → 121 → 109 → 106 → 92 | 12 | apart, merge_terms, factor, collect, factor, factor, factor_content, collect, merge_terms, factor, merge_terms, factor | 652 | 180 | `(12083 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `49e67b26d6cb` | 12740 → 134 → 128 → 111 → 107 → 86 → 83 | 6 | apart, merge_terms, factor, merge_terms, collect, apart | 656 | 134 | `(12740 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `0707732f7c32` | 12758 → 151 → 112 → 88 | 3 | collect, collect, collect | 647 | 151 | `(12758 leaves) equations of motion linear in field markers, coefficients over common denominators` |
| `220b746171bd` | 12915 → 169 → 154 → 140 → 133 → 131 → 129 → 129 → 132 → 132 → 126 → 117 → 103 | 12 | apart, merge_terms, factor, collect, factor, factor, factor_content, cancel, factor_content, collect, merge_terms, factor | 663 | 169 | `(12915 leaves) equations of motion linear in field markers, coefficients over common denominators` |

## nested_content_collect

Group `polynomial_structure`. Collect in x, then pull content and factors from each coefficient.

Inspired by: 2312.10816 factor_collect_with_gcd_content_per_basis_element; 2402.02215 collect_high_degree_poly_with_factored_power_content; 2512.23797 nested_collect_with_factored_content; 2607.14646 factor_content_with_algebraic_constants.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `58240a26bd7d` | 43 → 29 → 26 | 2 | factor, collect | 29 | 27 | `12 * y^2 * z - 12 * x * y * z - 6 * x * z^2 - 12 * y * z^2 - 24 * x * y + 24 * y^2 - 32 * y * z + 24 * x - 16 * y` |
| `6f6f4b85bc68` | 54 → 26 → 21 | 2 | factor, collect | 26 | 25 | `(54 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `a892b503afed` | 64 → 30 → 29 | 2 | collect, factor_content | 49 | 30 | `(64 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `406b4217a6f2` | 76 → 37 → 29 | 2 | factor, collect | 37 | 32 | `(76 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `90d50647eb70` | 92 → 32 → 27 | 2 | factor, collect | 32 | 32 | `(92 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `4db8e1d20137` | 96 → 53 → 39 | 2 | factor, collect | 53 | 43 | `(96 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `5df202352c2c` | 100 → 34 → 32 | 2 | collect, factor_content | 64 | 34 | `(100 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `061d0a2d967b` | 123 → 49 → 46 → 49 → 48 → 45 | 5 | collect, factor_content, num, factor_content, collect | 101 | 49 | `(123 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `d863e035797f` | 137 → 68 → 45 | 2 | factor, collect | 68 | 51 | `(137 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `fac32b32fcf1` | 162 → 102 → 62 | 2 | factor, collect | 102 | 68 | `(162 leaves) expanded polynomial whose x-coefficients carry factorable content` |
| `0559c7cacf68` | 179 → 69 → 64 | 2 | collect, factor_content | 153 | 69 | `(179 leaves) expanded polynomial whose x-coefficients carry factorable content` |

## pochhammer_eps

Group `series_coefficients`. The ep-coefficient of a Pochhammer ratio is the ratio times a harmonic-type sum.

Inspired by: 2404.12422 frobenius_log_derivative_of_factorial_ratio; 2503.02079 eps_coefficient_of_gamma_ratio_to_rational; 2508.18356 pochhammer_ratio_factor; 2606.17625 gamma_ratio_merge_shifted_arguments.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `32f8c2668f41` | 26 → 22 → 18 → 26 → 15 | 4 | apart, factor_content, merge_terms, factor | 18 | 18 | `b / (a + b) - a * b / (a + b) - a * b / (a + b)^2` |
| `9210a1a62d2e` | 30 → 20 → 19 | 2 | factor, collect | 20 | 20 | `b / (a + b) - b * (a + 2) / (a + b) - b * (a + 2) / (a + b)^2` |
| `384c1c1701b9` | 49 → 35 → 30 → 29 → 30 → 27 → 26 | 6 | apart, factor_content, apart, merge_terms, factor, factor_content | 37 | 35 | `(b + 1) / (2 * (a + b)) - a * (b + 1) / (4 * (a + b)) - a / (2 * (a + b)) - a * (b + 1) / (2 * (a + b)^2)` |
| `da2a07fd6e00` | 58 → 46 → 40 → 41 → 37 → 36 → 37 → 35 → 36 → 32 → 33 → 32 → 31 | 12 | apart, factor_content, apart, factor, factor_content, merge_terms, merge_terms, merge_terms, factor, factor, factor_content, apart | 52 | 46 | `(58 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=1` |
| `51262b31d4b0` | 120 → 77 → 66 | 2 | factor, collect | 77 | 77 | `(120 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `0513912962cc` | 154 → 144 → 105 → 102 → 91 → 87 → 83 → 86 → 93 → 91 → 83 → 80 → 76 | 12 | factor_content, apart, factor, factor_content, factor, factor, cancel, merge_terms, merge_terms, num, factor, factor | 129 | 105 | `(154 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `2eda5ed471f4` | 166 → 156 → 112 → 108 → 97 → 100 → 96 → 96 → 97 → 92 → 83 → 79 | 11 | factor_content, apart, factor, factor_content, merge_terms, factor, collect, merge_terms, merge_terms, collect, factor | 131 | 112 | `(166 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `7d9c93503128` | 166 → 112 → 101 → 77 → 70 → 66 → 63 | 6 | apart, merge_terms, factor, factor, factor, factor_content | 121 | 112 | `(166 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `d701223246c3` | 166 → 55 → 49 | 2 | factor, collect | 55 | 55 | `(166 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `e618457e4deb` | 221 → 197 → 223 → 151 → 142 → 133 | 5 | merge_terms, merge_terms, merge_terms, factor, factor_content | 209 | 196 | `(221 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `487d803ff934` | 251 → 270 → 249 → 218 → 171 → 160 | 5 | merge_terms, merge_terms, merge_terms, factor, factor_content | 235 | 235 | `(251 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=2` |
| `8216506d63a7` | 251 → 151 → 114 | 2 | factor, collect | 151 | 151 | `(251 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `ea2303220b06` | 251 → 151 → 122 | 2 | factor, collect | 151 | 151 | `(251 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `34615e5999fd` | 355 → 339 → 213 → 207 → 199 → 193 → 183 → 177 → 172 | 8 | factor_content, apart, factor, factor, factor, factor, factor, factor_content | 291 | 219 | `(355 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `2212de4c13ec` | 373 → 234 → 218 → 208 → 200 → 192 → 184 → 178 → 176 | 8 | apart, factor_content, factor, factor, factor, factor, factor, factor_content | 290 | 234 | `(373 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `38fd6e873f90` | 421 → 637 → 379 → 347 → 311 → 298 | 5 | factor, collect, collect, collect, collect | 396 | 396 | `(421 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `800ba5e8798b` | 430 → 249 → 188 | 2 | factor, collect | 249 | 249 | `(430 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=4` |
| `ad0e273e300a` | 533 → 663 → 644 → 603 → 567 → 409 | 5 | merge_terms, merge_terms, merge_terms, merge_terms, merge_terms | 513 | 513 | `(533 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=3` |
| `168c25087b99` | 616 → 370 → 347 → 335 → 323 → 312 → 308 → 306 | 7 | apart, factor_content, factor, factor, factor, factor, factor | 501 | 370 | `(616 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=4` |
| `5fa26e323747` | 616 → 370 → 347 → 334 → 321 → 310 → 299 → 290 → 282 → 274 | 9 | apart, factor_content, factor, factor, factor, factor, factor, factor, factor | 501 | 370 | `(616 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=4` |
| `bd63ae47892c` | 616 → 370 → 347 → 335 → 323 → 312 → 308 → 306 | 7 | apart, factor_content, factor, factor, factor, factor, factor | 501 | 370 | `(616 leaves) first ep-coefficient of a ratio of Pochhammer symbols, n=4` |

## pole_bucket_merge

Group `pole_structures`. Residues at the same pole merged bucket by bucket.

Inspired by: 2111.01102 localization_sum_over_fixed_points; 2211.05759 iterated_residue_integration_rational; 2405.00771 pole_bucket_residue_merge; 2412.16285 molien_weyl_iterated_residue_sum.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `33f632af76d4` | 58 → 29 → 28 | 2 | apart, factor | 39 | 29 | `3 * a / (z - a) + (1 - 2 * a - 3 * b) / (z - b) + (2 * a - 3 * b - 2) / (z - a) + (2 * a + 2 * b) / (z - b)` |
| `dd8d5ae6df5f` | 72 → 32 → 31 | 2 | apart, factor | 48 | 32 | `(72 leaves) residues collected from several sources, unsorted` |
| `57cac6b5a12a` | 76 → 62 → 42 → 40 | 3 | merge_terms, merge_terms, apart | 45 | 45 | `(76 leaves) residues collected from several sources, unsorted` |
| `99f4352e413d` | 77 → 34 → 33 → 33 → 33 → 34 → 34 → 33 → 34 → 32 → 31 | 10 | apart, factor, apart, cancel, apart, factor_content, merge_terms, apart, factor_content, factor | 43 | 34 | `(77 leaves) residues collected from several sources, unsorted` |
| `e4b06530d874` | 77 → 33 → 31 | 2 | apart, cancel | 46 | 33 | `(77 leaves) residues collected from several sources, unsorted` |
| `efe56cf5ed8a` | 87 → 38 → 48 → 50 → 46 → 47 → 45 → 45 → 46 → 46 → 38 → 36 → 35 | 12 | factor, apart, collect, apart, apart, factor, apart, factor, factor_content, den, collect, apart | 38 | 38 | `(87 leaves) residues collected from several sources, unsorted` |
| `71b9568417c4` | 88 → 45 → 43 → 42 | 3 | factor, collect, apart | 45 | 45 | `(88 leaves) residues collected from several sources, unsorted` |
| `fa6b41029c11` | 103 → 37 → 35 | 2 | factor, collect | 37 | 37 | `(103 leaves) residues collected from several sources, unsorted` |
| `e7bfc2734e6c` | 114 → 45 → 44 → 43 | 3 | apart, factor, factor | 67 | 45 | `(114 leaves) residues collected from several sources, unsorted` |
| `3d9ab6753657` | 117 → 84 → 63 → 60 → 58 → 59 → 60 → 60 → 59 → 57 → 58 → 56 → 55 | 12 | apart, merge_terms, factor, collect, apart, apart, factor_content, den, collect, apart, factor_content, apart | 92 | 84 | `(117 leaves) residues collected from several sources, unsorted` |
| `0721f54bc764` | 131 → 38 → 37 → 36 | 3 | apart, factor, factor | 54 | 38 | `(131 leaves) residues collected from several sources, unsorted` |
| `2dba9262ec54` | 134 → 98 → 93 → 82 → 76 → 80 → 67 → 66 → 63 → 62 | 9 | expand, merge_terms, merge_terms, merge_terms, merge_terms, merge_terms, collect, factor, apart | 98 | 90 | `(134 leaves) residues collected from several sources, unsorted` |
| `6622c5649424` | 134 → 81 → 64 → 58 → 57 → 56 | 5 | apart, merge_terms, factor, apart, collect | 88 | 81 | `(134 leaves) residues collected from several sources, unsorted` |
| `4c1e635e906c` | 136 → 90 → 68 → 64 → 63 → 62 | 5 | apart, merge_terms, factor, collect, apart | 100 | 90 | `(136 leaves) residues collected from several sources, unsorted` |
| `6a5c3bd1d4e4` | 140 → 45 → 44 → 43 | 3 | apart, factor, apart | 77 | 45 | `(140 leaves) residues collected from several sources, unsorted` |
| `9103ddafbc47` | 140 → 53 → 52 | 2 | apart, factor | 78 | 53 | `(140 leaves) residues collected from several sources, unsorted` |
| `657544f9f65c` | 161 → 65 → 65 → 65 → 66 → 66 → 65 → 64 → 63 → 61 → 62 → 58 | 11 | apart, factor, cancel, apart, factor_content, apart, merge_terms, factor, apart, factor, factor_content | 108 | 65 | `(161 leaves) residues collected from several sources, unsorted` |
| `afd3181d977a` | 163 → 101 → 80 → 77 → 76 | 4 | apart, merge_terms, factor, collect | 120 | 101 | `(163 leaves) residues collected from several sources, unsorted` |
| `98a9f155f069` | 168 → 86 → 65 → 62 → 60 | 4 | apart, merge_terms, factor, collect | 91 | 86 | `(168 leaves) residues collected from several sources, unsorted` |
| `ed5bec40ce2a` | 168 → 95 → 77 → 74 → 72 | 4 | apart, merge_terms, den, collect | 112 | 95 | `(168 leaves) residues collected from several sources, unsorted` |
| `aea81a72038b` | 174 → 94 → 79 → 75 → 73 → 72 | 5 | apart, merge_terms, factor, collect, apart | 99 | 94 | `(174 leaves) residues collected from several sources, unsorted` |
| `87eabadbb4a0` | 177 → 56 → 55 → 55 → 56 → 54 | 5 | apart, factor, factor, apart, merge_terms | 89 | 56 | `(177 leaves) residues collected from several sources, unsorted` |

## pole_recursion_block

Group `kinematic_structure`. Pole sum in h with residues rational in b: separate and factor per pole.

Inspired by: 2302.06625 zamolodchikov_residue_products_simplify; 2309.10846 symmetric_laurent_in_b_to_polynomial_in_c; 2508.18356 block_ansatz_subtraction_series_check; 2508.18356 pole_recursion_truncated_block.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `36f2fb60e067` | 79 → 57 → 54 → 51 → 49 | 4 | apart, factor, factor, collect | 72 | 57 | `(79 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `1790417fb090` | 82 → 67 → 53 → 49 → 48 → 49 → 49 → 47 | 7 | factor, expand, factor_content, expand, factor, factor, collect | 70 | 57 | `(82 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `42565ef158be` | 82 → 67 → 53 → 49 → 48 → 49 → 49 → 47 | 7 | factor, expand, factor_content, expand, factor, factor, collect | 72 | 57 | `(82 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `a3be33794373` | 82 → 64 → 50 → 48 → 47 | 4 | factor, factor, collect, expand | 72 | 57 | `(82 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `262ea8708488` | 85 → 57 → 54 → 51 → 49 | 4 | apart, factor, factor, collect | 72 | 57 | `(85 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `3a504ecd7871` | 85 → 57 → 54 → 51 → 49 | 4 | apart, factor, factor, collect | 59 | 57 | `(85 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `fa8bc0e760b8` | 159 → 83 → 80 → 77 → 74 → 72 → 71 | 6 | apart, factor, factor, factor, collect, collect | 119 | 83 | `(159 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `331868cd00bd` | 162 → 83 → 80 → 77 → 74 → 72 → 71 | 6 | apart, factor, factor, factor, collect, collect | 122 | 83 | `(162 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `40321a8eaeba` | 163 → 148 → 139 → 121 → 103 → 98 → 97 → 95 → 94 → 93 | 9 | factor, factor, factor, expand, factor, expand, collect, expand, factor_content | 164 | 112 | `(163 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `e05386e1238b` | 166 → 112 → 109 → 106 → 103 → 100 → 98 → 97 → 96 | 8 | apart, factor, factor, factor, factor, collect, factor_content, collect | 165 | 112 | `(166 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `7d9863299780` | 167 → 83 → 80 → 77 → 74 → 72 → 71 | 6 | apart, factor, factor, factor, collect, collect | 127 | 83 | `(167 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `9d7292b1f89e` | 167 → 83 → 80 → 77 → 74 → 72 → 71 | 6 | apart, factor, factor, factor, collect, collect | 127 | 83 | `(167 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `d5055c1f2450` | 167 → 83 → 80 → 77 → 74 → 72 → 71 | 6 | apart, factor, factor, factor, collect, collect | 127 | 83 | `(167 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `b3f49e125f0a` | 169 → 150 → 138 → 135 → 117 → 117 → 103 → 104 → 100 → 101 → 101 → 102 → 94 | 12 | merge_terms, den, collect, expand, factor_content, expand, expand, factor_content, collect, factor, factor, factor_content | 148 | 112 | `(169 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `d93000695f6d` | 169 → 168 → 150 → 132 → 131 → 113 → 114 → 100 → 100 → 96 → 96 → 95 → 93 | 12 | expand, factor, expand, expand, factor, expand, expand, factor, factor_content, factor_content, factor, factor_content | 165 | 112 | `(169 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `de6d151aac0c` | 169 → 112 → 109 → 106 → 103 → 100 → 98 → 97 → 96 | 8 | apart, factor, factor, factor, factor, collect, factor_content, collect | 165 | 112 | `(169 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `fb9f6b05c21a` | 169 → 112 → 109 → 106 → 103 → 100 → 99 → 98 → 96 | 8 | apart, factor, factor, factor, factor, collect, factor_content, collect | 165 | 112 | `(169 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `0f354eb20db7` | 442 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 127 → 126 | 9 | apart, factor, factor, factor, factor, collect, collect, collect, factor_content | 281 | 144 | `(442 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `552aa7d0a431` | 450 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 127 → 126 | 9 | apart, factor, factor, factor, factor, collect, collect, factor_content, collect | 289 | 144 | `(450 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `b7d890b2e896` | 450 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 127 → 126 | 9 | apart, factor, factor, factor, factor, collect, collect, factor_content, collect | 289 | 144 | `(450 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `b8170784c273` | 450 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 127 → 126 | 9 | apart, factor, factor, factor, factor, collect, collect, factor_content, collect | 289 | 144 | `(450 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `f73f516eebf0` | 450 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 126 → 125 | 9 | apart, factor, factor, factor, factor, collect, factor_content, collect, collect | 289 | 144 | `(450 leaves) truncated pole expansion of a block in h with degenerate pole positions` |
| `f744c4588f19` | 450 → 144 → 141 → 138 → 135 → 132 → 130 → 128 → 126 → 125 | 9 | apart, factor, factor, factor, factor, collect, factor_content, collect, collect | 289 | 144 | `(450 leaves) truncated pole expansion of a block in h with degenerate pole positions` |

## propagator_numerator_reduction

Group `pole_structures`. Reduce numerators against propagators: multivariable partial fractions, then merge.

Inspired by: 2312.00641 de_matrix_from_linear_forms_collect_coefficient; 2312.00641 ibp_relation_collect_factor_then_solve; 2503.02079 partial_fractions_for_termwise_integration.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `ec0187f6c585` | 26 → 29 → 24 → 21 | 3 | apart, factor_content, cancel | 22 | 22 | `(2 * m - x) / (2 * m * x * y + x^2 * y + x * y^2)` |
| `e4ff0e8600ee` | 28 → 26 → 21 → 19 → 18 | 4 | apart, factor_content, apart, factor_content | 23 | 23 | `(5 * m + 2 * x + 2 * y) / (m * x * y + x^2 * y + x * y^2)` |
| `33c786af2260` | 29 → 36 → 28 → 29 → 25 → 25 → 31 → 38 → 40 → 24 | 9 | apart, factor_content, apart, factor_content, apart, expand, merge_terms, factor_content, cancel | 25 | 25 | `(5 * m - 6 * x - y) / (2 * m * x * y + x^2 * y + x * y^2)` |
| `89ec07bf3e7e` | 29 → 28 → 35 → 35 → 31 → 25 → 20 | 6 | apart, expand, merge_terms, den, factor_content, apart | 24 | 24 | `(-2 * m - 4 * x - 4 * y) / (2 * m * x * y + x^2 * y + x * y^2)` |
| `5b615adf49ed` | 56 → 30 → 24 → 25 → 23 | 4 | apart, factor_content, apart, factor_content | 25 | 25 | `(7 * m + 4 * x + y) / (x * y * (3 * m + x + y)) + (8 * m + y) / (x * y * (3 * m + x + y)) + 1 / (x * (3 * m + x + y))` |
| `311b7ae9418d` | 60 → 36 → 29 → 25 → 23 → 25 → 24 → 22 | 7 | apart, factor_content, apart, factor_content, apart, factor_content, apart | 23 | 23 | `(60 leaves) numerators expressible through the propagators themselves` |
| `983c819607a5` | 72 → 30 → 24 → 23 → 21 | 4 | apart, factor_content, apart, factor_content | 23 | 23 | `(72 leaves) numerators expressible through the propagators themselves` |
| `075960feddea` | 80 → 36 → 28 → 27 → 24 | 4 | apart, factor_content, apart, factor_content | 25 | 25 | `(80 leaves) numerators expressible through the propagators themselves` |

## quadratic_pole_residues

Group `pole_structures`. Separate linear poles from irreducible quadratic ones and simplify each part.

Inspired by: 2312.00641 partial_fractions_in_root_variable_then_residue_matching; 2406.15549 conjugate_root_symmetrisation; 2406.15549 residues_at_quadratic_roots.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `9a8ecbcc744f` | 147 → 68 → 59 → 56 → 54 → 56 → 60 → 56 → 53 | 8 | apart, merge_terms, factor, collect, factor_content, apart, factor_content, merge_terms | 93 | 68 | `(147 leaves) residues at quadratic and linear poles combined into one quotient` |
| `975845408cf2` | 158 → 62 → 51 → 50 | 3 | apart, apart, apart | 106 | 62 | `(158 leaves) residues at quadratic and linear poles combined into one quotient` |
| `77f3ae7c9131` | 164 → 64 → 53 → 53 → 54 → 58 → 53 → 51 → 50 | 8 | apart, apart, factor_content, apart, merge_terms, apart, factor_content, apart | 117 | 64 | `(164 leaves) residues at quadratic and linear poles combined into one quotient` |
| `55c4401bb522` | 170 → 64 → 53 → 57 → 56 → 54 → 55 → 52 → 51 | 8 | apart, apart, apart, factor_content, apart, apart, factor_content, apart | 114 | 64 | `(170 leaves) residues at quadratic and linear poles combined into one quotient` |
| `7c0a019e8a32` | 170 → 66 → 55 → 54 → 55 → 58 → 55 → 54 → 53 | 8 | apart, apart, factor_content, apart, apart, factor_content, apart, apart | 117 | 66 | `(170 leaves) residues at quadratic and linear poles combined into one quotient` |
| `a115fd3dbd26` | 170 → 64 → 55 → 52 → 52 → 80 → 63 → 50 | 7 | apart, merge_terms, factor, apart, expand, merge_terms, merge_terms | 112 | 64 | `(170 leaves) residues at quadratic and linear poles combined into one quotient` |
| `e0634d5f45e9` | 170 → 63 → 52 → 51 → 55 → 54 → 51 → 50 | 7 | apart, apart, factor_content, apart, factor_content, merge_terms, apart | 120 | 63 | `(170 leaves) residues at quadratic and linear poles combined into one quotient` |
| `3c5089104a69` | 173 → 65 → 58 → 53 | 3 | apart, merge_terms, factor | 108 | 65 | `(173 leaves) residues at quadratic and linear poles combined into one quotient` |
| `83c369a00394` | 173 → 64 → 57 → 52 → 50 | 4 | apart, merge_terms, factor, collect | 121 | 64 | `(173 leaves) residues at quadratic and linear poles combined into one quotient` |
| `a1da6dc2bcfe` | 174 → 68 → 61 → 56 → 58 → 59 → 55 | 6 | apart, merge_terms, factor, factor_content, apart, factor_content | 121 | 68 | `(174 leaves) residues at quadratic and linear poles combined into one quotient` |
| `9707cf0e91a9` | 178 → 59 → 48 → 47 | 3 | apart, apart, apart | 111 | 59 | `(178 leaves) residues at quadratic and linear poles combined into one quotient` |
| `e2da5ff57405` | 178 → 75 → 65 → 55 → 55 → 55 → 57 → 60 → 60 → 56 → 53 | 10 | apart, merge_terms, factor, apart, apart, factor_content, apart, factor, factor_content, merge_terms | 120 | 66 | `(178 leaves) residues at quadratic and linear poles combined into one quotient` |
| `3a8a3dd06eb0` | 179 → 62 → 51 → 50 → 53 → 57 → 52 → 49 | 7 | apart, apart, apart, factor_content, apart, factor_content, merge_terms | 111 | 62 | `(179 leaves) residues at quadratic and linear poles combined into one quotient` |
| `a3316a449020` | 184 → 69 → 58 → 48 → 48 → 64 → 56 → 48 → 45 | 8 | apart, factor, factor, apart, expand, merge_terms, merge_terms, apart | 120 | 58 | `(184 leaves) residues at quadratic and linear poles combined into one quotient` |
| `7522bf251b64` | 260 → 84 → 75 → 72 → 76 → 75 → 73 → 73 → 77 → 74 → 71 | 10 | apart, merge_terms, factor, apart, factor_content, apart, apart, apart, factor_content, merge_terms | 160 | 84 | `(260 leaves) residues at quadratic and linear poles combined into one quotient` |
| `49c8f6afe722` | 288 → 76 → 69 → 64 → 64 → 68 → 66 → 63 | 7 | apart, merge_terms, factor, factor_content, apart, factor_content, merge_terms | 166 | 76 | `(288 leaves) residues at quadratic and linear poles combined into one quotient` |
| `78342239c43d` | 302 → 85 → 74 → 73 → 71 → 75 → 74 → 69 | 7 | apart, apart, factor_content, collect, apart, factor_content, merge_terms | 197 | 85 | `(302 leaves) residues at quadratic and linear poles combined into one quotient` |
| `a1d9f9c02c5f` | 303 → 80 → 73 → 68 → 66 | 4 | apart, merge_terms, factor, collect | 181 | 80 | `(303 leaves) residues at quadratic and linear poles combined into one quotient` |
| `609955bd120c` | 305 → 104 → 91 → 81 → 71 → 69 → 67 | 6 | apart, merge_terms, cancel, factor, factor, collect | 188 | 84 | `(305 leaves) residues at quadratic and linear poles combined into one quotient` |
| `b94f8bfee2f2` | 311 → 84 → 88 → 82 → 77 → 76 → 76 → 80 → 80 → 74 → 71 | 10 | apart, apart, merge_terms, factor, apart, merge_terms, factor_content, apart, factor_content, merge_terms | 196 | 84 | `(311 leaves) residues at quadratic and linear poles combined into one quotient` |
| `905f6d110768` | 313 → 81 → 85 → 84 → 81 → 74 → 69 → 69 → 73 → 71 → 70 → 68 | 11 | apart, apart, factor_content, merge_terms, merge_terms, factor, apart, apart, factor, factor_content, merge_terms | 194 | 81 | `(313 leaves) residues at quadratic and linear poles combined into one quotient` |
| `e7fa0315cc18` | 313 → 83 → 72 → 70 → 69 | 4 | apart, apart, collect, apart | 191 | 83 | `(313 leaves) residues at quadratic and linear poles combined into one quotient` |
| `b9e7c34b7f29` | 316 → 81 → 74 → 69 → 69 → 70 → 74 → 71 → 68 | 8 | apart, merge_terms, factor, apart, factor_content, apart, factor_content, merge_terms | 193 | 81 | `(316 leaves) residues at quadratic and linear poles combined into one quotient` |

## rationalising_substitution

Group `specialisation`. Rationalised square roots leave nested quotients that factor neatly.

Inspired by: 2404.15020 series_quotient_with_rationalisable_sqrt; 2412.08411 nested_radical_denesting_via_rationalisation; 2507.18304 unitarity_substitution_then_combine_betas; 2512.23791 rationalising_substitution_even_function.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `a11905063c71` | 56 → 32 → 29 | 2 | factor, collect | 32 | 30 | `(a * (2 - (1 - w^2) / (w^2 + 1)) + 8 * w^2 / (w^2 + 1)^2) / (2 - (1 - w^2)^2 / (w^2 + 1)^2)` |
| `218caa9c8ab7` | 83 → 39 → 36 → 33 | 3 | factor, collect, collect | 39 | 39 | `(83 leaves) expression in a root after a rationalising half-angle substitution` |
| `39e9bbd1d76a` | 83 → 43 → 40 → 38 | 3 | factor, collect, collect | 43 | 43 | `(83 leaves) expression in a root after a rationalising half-angle substitution` |
| `b255930aa901` | 83 → 42 → 39 → 36 | 3 | factor, collect, collect | 42 | 42 | `(83 leaves) expression in a root after a rationalising half-angle substitution` |
| `e83b2718b0df` | 83 → 43 → 40 → 37 | 3 | factor, collect, collect | 43 | 43 | `(83 leaves) expression in a root after a rationalising half-angle substitution` |
| `b2b5fa016c77` | 89 → 42 → 39 → 36 | 3 | apart, factor, collect | 46 | 42 | `(89 leaves) expression in a root after a rationalising half-angle substitution` |
| `036cc47469d2` | 90 → 26 → 21 | 2 | collect, expand | 29 | 24 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `31253f45f5aa` | 90 → 38 → 39 → 36 | 3 | apart, factor, collect | 44 | 38 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `9c3b13417557` | 90 → 24 → 23 → 22 | 3 | apart, factor, factor_content | 30 | 24 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `a7fd35486d59` | 90 → 29 → 27 → 20 | 3 | collect, factor_content, apart | 26 | 26 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `c4f3d588eb1d` | 90 → 41 → 38 | 2 | factor, collect | 41 | 40 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `cd2164bd90d6` | 90 → 40 → 41 → 39 | 3 | apart, factor, collect | 46 | 40 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `fa497ec5115d` | 90 → 23 → 20 | 2 | collect, expand | 26 | 23 | `(90 leaves) expression in a root after a rationalising half-angle substitution` |
| `3d319be9be92` | 99 → 49 → 44 → 41 | 3 | factor, collect, collect | 49 | 49 | `(99 leaves) expression in a root after a rationalising half-angle substitution` |
| `9438ff3dbf6b` | 99 → 48 → 44 → 41 → 40 | 4 | factor, collect, collect, factor | 48 | 48 | `(99 leaves) expression in a root after a rationalising half-angle substitution` |
| `9601416f2dd0` | 99 → 45 → 39 → 36 | 3 | factor, collect, collect | 45 | 45 | `(99 leaves) expression in a root after a rationalising half-angle substitution` |
| `0dd9b84d5357` | 100 → 33 → 32 | 2 | factor, collect | 33 | 33 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `1763e80bd355` | 100 → 43 → 40 → 37 | 3 | factor, collect, collect | 43 | 43 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `1fe1b9fe9703` | 100 → 52 → 46 → 43 | 3 | num, collect, collect | 52 | 52 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `300bcd2b2053` | 100 → 49 → 43 → 40 | 3 | factor, collect, collect | 49 | 49 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `413e0199b7d0` | 100 → 34 → 31 → 30 | 3 | factor, collect, collect | 34 | 34 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `95b87ca9d7fc` | 100 → 45 → 40 → 37 | 3 | factor, collect, collect | 45 | 45 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |
| `9f82e479cdc2` | 100 → 46 → 43 → 40 | 3 | factor, collect, collect | 46 | 46 | `(100 leaves) expression in a root after a rationalising half-angle substitution` |

## region_sum

Group `pole_structures`. Pole terms cancel only after combining regions; merge the ep-pole bucket.

Inspired by: 2410.18177 eps_expansion_collect_by_transcendental_letters; 2508.14298 region_sum_pole_cancellation; 2606.03619 dimension_pole_substitution_then_eps_series.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `8b1496775ef8` | 58 → 59 → 61 → 68 → 59 → 57 → 56 → 53 → 50 → 50 → 53 → 51 → 47 | 12 | factor, factor_content, merge_terms, den, collect, factor, factor, apart, apart, merge_terms, factor_content, factor | 62 | 55 | `(58 leaves) region-by-region contributions, each with 1/ep poles` |
| `f3703fd06c03` | 58 → 49 → 49 → 50 → 48 → 51 → 42 | 6 | apart, factor_content, apart, factor_content, merge_terms, factor | 62 | 49 | `(58 leaves) region-by-region contributions, each with 1/ep poles` |
| `6139f7289cc2` | 63 → 61 → 65 → 68 → 64 → 62 → 69 → 62 → 55 → 56 → 54 → 52 | 11 | apart, expand, factor_content, merge_terms, merge_terms, merge_terms, num, collect, factor, factor_content, factor | 67 | 58 | `(63 leaves) region-by-region contributions, each with 1/ep poles` |
| `72faad02112e` | 68 → 46 → 49 → 46 → 56 → 42 | 5 | apart, merge_terms, apart, merge_terms, factor | 72 | 46 | `(68 leaves) region-by-region contributions, each with 1/ep poles` |
| `a73e42872f53` | 68 → 55 → 52 → 52 → 50 → 52 → 49 | 6 | apart, expand, merge_terms, factor, merge_terms, factor | 72 | 55 | `(68 leaves) region-by-region contributions, each with 1/ep poles` |
| `cc240ddb83a5` | 68 → 62 → 59 → 59 → 55 → 56 → 54 | 6 | apart, expand, merge_terms, factor, merge_terms, apart | 72 | 62 | `(68 leaves) region-by-region contributions, each with 1/ep poles` |
| `d690aac882d6` | 68 → 71 → 67 → 65 → 60 → 64 → 71 → 63 → 61 → 62 → 58 → 51 | 11 | factor, factor, apart, merge_terms, factor_content, merge_terms, apart, collect, merge_terms, factor_content, factor | 72 | 59 | `(68 leaves) region-by-region contributions, each with 1/ep poles` |
| `37afe725592f` | 72 → 71 → 68 → 69 → 65 → 63 → 62 → 73 → 68 → 67 → 74 → 56 → 51 | 12 | factor, apart, factor_content, factor, merge_terms, factor_content, merge_terms, den, collect, merge_terms, factor, apart | 76 | 56 | `(72 leaves) region-by-region contributions, each with 1/ep poles` |
| `3d5f3ffe3d80` | 72 → 57 → 53 → 58 → 55 → 51 → 58 → 50 → 48 → 48 → 47 → 41 | 11 | merge_terms, factor, collect, apart, merge_terms, merge_terms, apart, collect, merge_terms, factor, factor | 76 | 47 | `(72 leaves) region-by-region contributions, each with 1/ep poles` |
| `5753ba694735` | 95 → 86 → 83 → 84 → 81 → 83 → 79 → 76 → 75 | 8 | apart, expand, merge_terms, apart, merge_terms, apart, merge_terms, factor | 100 | 86 | `(95 leaves) region-by-region contributions, each with 1/ep poles` |
| `019a00da07b2` | 96 → 80 → 77 → 78 → 75 → 77 → 73 → 70 → 69 | 8 | apart, expand, merge_terms, apart, merge_terms, apart, merge_terms, factor | 96 | 80 | `(96 leaves) region-by-region contributions, each with 1/ep poles` |
| `091e49146b06` | 107 → 91 → 88 → 87 → 85 → 86 → 84 | 6 | apart, expand, merge_terms, factor, merge_terms, apart | 107 | 91 | `(107 leaves) region-by-region contributions, each with 1/ep poles` |
| `88d8486d4077` | 107 → 89 → 86 → 86 → 83 → 86 → 81 | 6 | apart, expand, merge_terms, factor, merge_terms, apart | 107 | 89 | `(107 leaves) region-by-region contributions, each with 1/ep poles` |
| `02388fcdbeb2` | 108 → 85 → 84 → 83 → 82 → 78 → 86 → 77 | 7 | apart, merge_terms, apart, merge_terms, factor, merge_terms, factor | 108 | 85 | `(108 leaves) region-by-region contributions, each with 1/ep poles` |
| `361f480cba3a` | 110 → 87 → 86 → 85 → 82 | 4 | apart, expand, merge_terms, factor | 110 | 87 | `(110 leaves) region-by-region contributions, each with 1/ep poles` |
| `9b5cb94f9422` | 114 → 90 → 87 → 86 → 84 → 85 → 84 → 87 → 86 → 85 → 83 | 10 | apart, expand, merge_terms, den, merge_terms, apart, apart, factor_content, merge_terms, den | 114 | 90 | `(114 leaves) region-by-region contributions, each with 1/ep poles` |
| `d28e32c98c90` | 115 → 94 → 91 → 89 → 88 → 89 → 87 | 6 | apart, expand, merge_terms, den, merge_terms, apart | 115 | 94 | `(115 leaves) region-by-region contributions, each with 1/ep poles` |
| `95d11f4d1d25` | 128 → 124 → 121 → 122 → 118 → 116 → 117 → 115 → 117 → 113 | 9 | apart, expand, merge_terms, apart, merge_terms, merge_terms, apart, merge_terms, apart | 128 | 124 | `(128 leaves) region-by-region contributions, each with 1/ep poles` |
| `3442cddc1e4b` | 132 → 118 → 115 → 116 → 114 → 112 → 113 → 110 → 112 → 111 → 108 → 111 → 107 | 12 | apart, expand, merge_terms, apart, merge_terms, merge_terms, apart, apart, merge_terms, apart, merge_terms, apart | 136 | 118 | `(132 leaves) region-by-region contributions, each with 1/ep poles` |
| `5e4ffef7db20` | 145 → 117 → 117 → 116 → 117 → 119 → 117 → 117 → 113 | 8 | apart, merge_terms, collect, factor, factor_content, factor, apart, factor_content | 145 | 117 | `(145 leaves) region-by-region contributions, each with 1/ep poles` |
| `b8d1b4227c88` | 146 → 125 → 122 → 121 → 120 → 121 → 119 → 120 → 119 → 118 | 9 | apart, expand, apart, merge_terms, merge_terms, den, apart, factor_content, factor | 146 | 125 | `(146 leaves) region-by-region contributions, each with 1/ep poles` |
| `e3d4f1014fa0` | 146 → 125 → 122 → 123 → 121 → 122 → 122 → 121 → 120 | 8 | apart, expand, merge_terms, apart, merge_terms, merge_terms, apart, den | 146 | 125 | `(146 leaves) region-by-region contributions, each with 1/ep poles` |
| `da2974f5269e` | 149 → 119 → 116 → 117 → 117 → 116 → 115 → 118 → 113 | 8 | apart, expand, merge_terms, merge_terms, den, apart, merge_terms, apart | 149 | 119 | `(149 leaves) region-by-region contributions, each with 1/ep poles` |

## relative_correction

Group `series_coefficients`. Series coefficient in the coupling, then factor.

Inspired by: 2210.14916 perturbative_unit_normalisation_series; 2402.02215 relative_correction_ratio_reparametrised_series; 2607.12151 truncated_series_ratio.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `95eca9c42e0c` | 33 → 26 → 24 | 2 | collect, factor | 33 | 25 | `a^2 * x^2 - 2 * a^2 * x + 4 * a * x^2 - 9 * a * x + 3 * x^2 - 8 * x + 2` |
| `1ad5216e4c6f` | 49 → 36 → 27 → 29 → 28 → 26 | 5 | factor, collect, num, factor_content, collect | 36 | 33 | `3 * a^3 * x^2 - a^3 * x^3 + 7 * a^2 * x^2 + 3 * a * x^3 + 4 * a * x^2 + 2 * x^3 - a * x - x` |
| `1e6224236b96` | 57 → 34 → 26 | 2 | factor, collect | 34 | 34 | `2 * a^3 * x^2 - a^3 * x^3 - 4 * a^2 * x^3 + 10 * a^2 * x^2 - 4 * a * x^3 + 15 * a * x^2 - a * x + 6 * x^2 - 2 * x` |
| `3bf0a7f9065f` | 62 → 39 → 30 | 2 | factor, collect | 39 | 38 | `(62 leaves) order-g^3 coefficient of a reparametrised ratio` |
| `8c1e17a114b9` | 62 → 39 → 32 → 30 | 3 | factor, collect, factor | 39 | 37 | `(62 leaves) order-g^3 coefficient of a reparametrised ratio` |
| `f84b90d0df54` | 62 → 38 → 28 | 2 | factor, collect | 38 | 36 | `(62 leaves) order-g^3 coefficient of a reparametrised ratio` |

## spurious_pole_pairs

Group `pole_structures`. Spurious poles cancel inside matched pairs only.

Inspired by: 2111.01102 localization_sum_over_fixed_points; 2210.14916 coincident_point_shift_series_finite_part; 2512.23791 crossing_symmetry_check_with_spurious_pole; 2606.03619 zero_test_modulo_linear_identities_fixedpoint.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `248ccdeba795` | 92 → 83 → 70 → 62 → 49 | 4 | merge_terms, factor, merge_terms, den | 96 | 83 | `(92 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `dbf7ebd63d33` | 96 → 80 → 69 → 62 → 52 | 4 | merge_terms, factor, merge_terms, den | 98 | 80 | `(96 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `fb6770edb602` | 100 → 89 → 78 → 69 → 58 | 4 | merge_terms, factor, merge_terms, factor | 102 | 89 | `(100 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `218b46df91a6` | 102 → 68 → 70 → 48 → 35 | 4 | merge_terms, factor_content, merge_terms, factor | 76 | 58 | `(102 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `ea4cd1c64625` | 102 → 87 → 75 → 64 → 52 | 4 | merge_terms, den, merge_terms, den | 104 | 87 | `(102 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `72c978f22d17` | 108 → 91 → 78 → 68 → 58 | 4 | merge_terms, merge_terms, den, den | 112 | 91 | `(108 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `9856427099d5` | 108 → 90 → 76 → 63 → 50 | 4 | merge_terms, merge_terms, factor, den | 112 | 90 | `(108 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `10528a307f83` | 110 → 88 → 73 → 60 → 52 → 51 → 48 | 6 | merge_terms, merge_terms, factor, factor, apart, apart | 112 | 88 | `(110 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `13c62eb56947` | 110 → 92 → 75 → 62 → 52 | 4 | merge_terms, merge_terms, factor, factor | 112 | 92 | `(110 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `7a3f013d075c` | 110 → 93 → 80 → 69 → 59 | 4 | merge_terms, merge_terms, factor, den | 112 | 93 | `(110 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `36da35a351b6` | 137 → 123 → 109 → 99 → 89 → 76 → 68 → 67 | 7 | merge_terms, merge_terms, factor, merge_terms, factor, factor, apart | 141 | 123 | `(137 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `8dc46a31625b` | 137 → 93 → 84 → 76 → 71 → 58 → 57 → 54 | 7 | apart, merge_terms, den, merge_terms, factor, apart, apart | 141 | 93 | `(137 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `4783f49657e7` | 140 → 100 → 81 → 71 → 65 → 55 | 5 | apart, merge_terms, factor, merge_terms, factor | 142 | 100 | `(140 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `3dd3d4815da0` | 143 → 59 → 54 → 40 → 39 → 37 | 5 | apart, merge_terms, factor, merge_terms, num | 80 | 59 | `(143 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `b691cc6482b8` | 147 → 128 → 115 → 106 → 93 → 86 → 76 | 6 | merge_terms, factor, merge_terms, factor, merge_terms, factor | 149 | 128 | `(147 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `03395d6d7d34` | 148 → 132 → 118 → 105 → 95 → 89 → 79 | 6 | merge_terms, factor, merge_terms, den, merge_terms, factor | 150 | 132 | `(148 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `0645c612d412` | 149 → 133 → 118 → 109 → 102 → 95 → 84 → 82 → 80 | 8 | merge_terms, merge_terms, factor, den, merge_terms, factor, apart, apart | 151 | 133 | `(149 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `823f0d9c791b` | 153 → 140 → 127 → 115 → 101 → 90 → 80 → 79 | 7 | merge_terms, merge_terms, merge_terms, factor, factor, den, apart | 155 | 140 | `(153 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `8b8e6c8829d5` | 155 → 138 → 121 → 111 → 101 → 95 → 81 | 6 | merge_terms, merge_terms, den, factor, merge_terms, factor | 157 | 138 | `(155 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `454f17f9a7d1` | 177 → 142 → 132 → 124 → 117 → 107 → 101 → 91 → 90 → 87 | 9 | apart, merge_terms, den, merge_terms, den, merge_terms, factor, apart, apart | 179 | 142 | `(177 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `3e3087bded66` | 186 → 171 → 159 → 149 → 136 → 129 → 119 → 113 → 100 | 8 | merge_terms, den, merge_terms, factor, merge_terms, den, merge_terms, factor | 188 | 171 | `(186 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `f3c627b58d6e` | 190 → 124 → 103 → 95 → 84 → 80 → 70 | 6 | apart, apart, merge_terms, factor, merge_terms, den | 194 | 124 | `(190 leaves) divided-difference-like pairs with a spurious pole at x=y` |
| `33fe0d23a4b1` | 198 → 147 → 134 → 121 → 112 → 104 → 99 → 86 → 85 → 82 → 83 → 81 | 11 | apart, merge_terms, den, merge_terms, factor, merge_terms, factor, apart, apart, merge_terms, num | 200 | 147 | `(198 leaves) divided-difference-like pairs with a spurious pole at x=y` |

## virasoro_gram_inverse

Group `matrix_inverses`. Inverse Gram (Kac) matrix contracted with vectors; Kac-determinant factors cancel.

Inspired by: 2406.15549 gram_inverse_bilinear_then_cancel; 2407.12986 gram_matrix_inverse_contraction_then_log_series_large_c; 2407.12986 gram_matrix_inverse_quadratic_form.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `716a343036f3` | 30 → 18 → 17 | 2 | factor, collect | 18 | 18 | `-12 * h / ((8 * h^2 + 4 * h) * (c / 2 + 4 * h) - 36 * h^2)` |
| `149e8ad45192` | 69 → 22 → 21 | 2 | cancel, collect | 22 | 22 | `(69 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `2f5f8d922ad1` | 69 → 29 → 26 | 2 | num, collect | 28 | 28 | `(69 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `6bcba0b4785b` | 69 → 28 → 27 | 2 | factor, collect | 28 | 28 | `(69 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `857cd5d7cf5f` | 69 → 22 → 21 | 2 | cancel, collect | 22 | 22 | `(69 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `ff71b2e24ba1` | 77 → 31 → 28 | 2 | num, collect | 30 | 30 | `(77 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `d8c55ca1ad52` | 106 → 34 → 31 | 2 | num, collect | 33 | 33 | `(106 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `06c926bee894` | 107 → 32 → 31 | 2 | apart, collect | 33 | 32 | `(107 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `8caa78c1acfc` | 107 → 36 → 33 | 2 | num, collect | 35 | 35 | `(107 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `d6e82b503cfa` | 107 → 33 → 32 | 2 | factor, collect | 33 | 33 | `(107 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `f257b5bfed15` | 107 → 31 → 30 | 2 | apart, collect | 33 | 31 | `(107 leaves) Kac-Gram matrix at level 2, inverse by adjugate, contracted with integer vectors` |
| `047363fb8f23` | 268 → 58 → 57 → 56 → 55 | 4 | factor, collect, collect, collect | 58 | 58 | `(268 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `19f51c98cff5` | 405 → 50 → 49 → 48 | 3 | factor, collect, collect | 50 | 50 | `(405 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `2974c717a798` | 405 → 79 → 78 → 80 → 70 → 69 → 54 → 53 → 52 | 8 | apart, collect, merge_terms, den, factor_content, apart, collect, collect | 69 | 69 | `(405 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `6076db10aeba` | 405 → 69 → 67 → 66 → 65 | 4 | factor, collect, collect, collect | 69 | 69 | `(405 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `dbc000e224d3` | 558 → 59 → 58 → 57 | 3 | apart, collect, collect | 65 | 59 | `(558 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `a98b6130078a` | 681 → 69 → 67 → 66 → 65 | 4 | factor, collect, collect, collect | 69 | 69 | `(681 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `9071a38ef784` | 694 → 74 → 72 → 71 → 70 | 4 | factor, collect, collect, collect | 74 | 74 | `(694 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `7d512319cb99` | 696 → 67 → 65 → 64 → 63 → 62 | 5 | apart, factor, collect, factor_content, collect | 70 | 67 | `(696 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `b7dc1628ea01` | 696 → 71 → 69 → 68 → 67 | 4 | apart, factor, collect, collect | 77 | 71 | `(696 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `e0594fe5495a` | 829 → 80 → 74 → 73 → 72 → 71 | 5 | factor, collect, collect, merge_terms, collect | 80 | 80 | `(829 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |
| `da54c7761002` | 830 → 80 → 76 → 75 → 74 → 73 | 5 | factor, collect, factor, collect, collect | 80 | 80 | `(830 leaves) Kac-Gram matrix at level 3, inverse by adjugate, contracted with integer vectors` |

## weyl_character_b2

Group `characters`. Bialternant quotient: factor the Weyl denominator out of the numerator.

Inspired by: 2111.01102 laurent_character_cancel_then_expand; 2412.16285 weyl_character_bialternant_quotient.

| Slot | Leaves path | Steps | Operations | One-shot best | Single-action best | Input (≤120 chars) |
|---|---|---:|---|---:|---:|---|
| `16da5d927f66` | 109 → 57 → 50 → 47 | 3 | apart, expand, collect | 92 | 57 | `(109 leaves) B2 Weyl-character bialternant for highest weight (2, 0) (doubled exponents)` |
| `a98e82bbc645` | 109 → 19 → 14 | 2 | apart, expand | 35 | 19 | `(109 leaves) B2 Weyl-character bialternant for highest weight (1, 0) (doubled exponents)` |
| `b9861d3ffcf9` | 109 → 106 → 103 → 100 → 97 → 96 → 95 → 92 → 92 → 91 → 92 → 88 | 11 | apart, apart, collect, merge_terms, factor_content, factor_content, expand, collect, num, merge_terms, factor_content | 109 | 106 | `(109 leaves) B2 Weyl-character bialternant for highest weight (3, 0) (doubled exponents)` |
| `f7792627777e` | 109 → 106 → 103 → 102 → 95 → 93 → 92 → 91 → 90 → 91 → 90 → 89 | 11 | apart, apart, factor_content, factor_content, merge_terms, collect, num, num, collect, num, num | 109 | 106 | `(109 leaves) B2 Weyl-character bialternant for highest weight (4, 0) (doubled exponents)` |
| `39710c1b7a00` | 117 → 108 → 105 → 102 → 96 → 94 → 92 → 92 → 91 → 90 → 91 → 90 → 89 | 12 | apart, merge_terms, factor_content, factor_content, collect, merge_terms, collect, num, num, collect, num, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (2, 1) (doubled exponents)` |
| `52dc8865b6b8` | 117 → 45 → 38 → 40 → 36 → 36 → 38 → 36 → 31 | 8 | apart, expand, expand, merge_terms, merge_terms, apart, merge_terms, factor | 50 | 45 | `(117 leaves) B2 Weyl-character bialternant for highest weight (1, 1) (doubled exponents)` |
| `8279df34b4f9` | 117 → 108 → 105 → 102 → 99 → 98 → 92 → 91 → 90 → 89 → 89 → 88 | 11 | apart, merge_terms, apart, merge_terms, factor_content, factor_content, collect, num, num, collect, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (4, 3) (doubled exponents)` |
| `948eee5ebdcc` | 117 → 108 → 105 → 102 → 96 → 94 → 92 → 91 → 90 → 91 → 90 → 89 | 11 | apart, merge_terms, factor_content, factor_content, collect, merge_terms, num, num, collect, num, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (3, 3) (doubled exponents)` |
| `9fc8c1ec3d94` | 117 → 121 → 105 → 92 | 3 | apart, factor, factor_content | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (2, 2) (doubled exponents)` |
| `c7f60f7e0377` | 117 → 108 → 105 → 102 → 99 → 96 → 89 → 89 → 88 → 88 → 87 | 10 | apart, apart, merge_terms, merge_terms, factor_content, factor_content, collect, num, collect, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (4, 1) (doubled exponents)` |
| `e5b5ef4ec423` | 117 → 114 → 100 → 95 → 94 → 93 | 5 | factor, cancel, collect, num, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (3, 2) (doubled exponents)` |
| `f4d374b2ee0b` | 117 → 108 → 105 → 96 → 95 → 94 → 94 → 93 | 7 | apart, factor, factor_content, cancel, num, factor_content, apart | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (4, 2) (doubled exponents)` |
| `fc54e6a445ee` | 117 → 108 → 105 → 102 → 99 → 93 → 91 → 90 → 89 → 89 → 88 | 10 | apart, merge_terms, merge_terms, factor_content, factor_content, collect, num, num, collect, num | 117 | 108 | `(117 leaves) B2 Weyl-character bialternant for highest weight (4, 4) (doubled exponents)` |

