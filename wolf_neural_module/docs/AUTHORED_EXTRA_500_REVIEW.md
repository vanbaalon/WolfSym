# Review sheet: authored-extra candidate collection

Status: assistant-designed; **human review pending**. Every row passed exact kernel equality and eight independent domain-guarded Fraction evaluations. References are equivalent or best-known representations, not global optima. All records are `split="unassigned"` and `training_admitted=false`.

Large inputs are shown by construction (family, parameters, operations); small ones by written text.

## bilinear_transform

Ancestry group `signal_processing`; declared kinship to existing lineages: nested_rational (train, shared_theme).

Phenomenon: Bilinear transform of a first-order low-pass section.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `6a41ff2681b7` | literal-first | literal | 14 → 17 | closed_form_equivalent | `1/(k*(z-1)/(z+1)+a)` | `(z+1)/(k*(z-1)+a*(z+1))` |
| `2ed2ac0f4c3a` | system=lead_lag | procedural | 27 → 25 | closed_form_equivalent | `(a + k * (z - 1) / (z + 1)) / (b + k * (z - 1) / (z + 1))` | `(a * (z + 1) + k * (z - 1)) / (b * (z + 1) + k * (z - 1))` |
| `3a2fd16b0d72` | system=cascade_two | procedural | 29 → 62 | single_quotient_normal_form | `1 / ((a + k * (z - 1) / (z + 1)) * (b + k * (z - 1) / (z + 1)))` | `(z^2 + 2 * z + 1) / (a * b * z^2 + a * k * z^2 + b * k * z^2 + k^2 * z^2 + 2 * a * b * z - 2 * k^2 * z + a * b - a * k - b * k + k^2)` |
| `4155f5f5d4f4` | system=biquad_bandpass | procedural | 39 → 36 | closed_form_equivalent | `k * (z - 1) / ((a * k * (z - 1) / (z + 1) + k^2 * (z - 1)^2 / (z + 1)^2 + b) * (z + 1))` | `k * (z - 1) * (z + 1) / (a * k * (z - 1) * (z + 1) + k^2 * (z - 1)^2 + b * (z + 1)^2)` |
| `a4341da768c0` | system=notch | procedural | 46 → 46 | closed_form_equivalent | `(k^2 * (z - 1)^2 / (z + 1)^2 + b) / (a * k * (z - 1) / (z + 1) + k^2 * (z - 1)^2 / (z + 1)^2 + b)` | `(k^2 * (z - 1)^2 + b * (z + 1)^2) / (a * k * (z - 1) * (z + 1) + k^2 * (z - 1)^2 + b * (z + 1)^2)` |
| `f7330f329b7b` | system=fourth_order_symbolic | procedural | 59 → 64 | closed_form_equivalent | `1 / (a * k^3 * (z - 1)^3 / (z + 1)^3 + k^4 * (z - 1)^4 / (z + 1)^4 + b * k^2 * (z - 1)^2 / (z + 1)^2 + c * k * (z - 1) / (z + 1) + f)` | `(64 leaves; hand_derived_closed_form)` |
| `17b0c2e243d3` | system=butterworth4 | procedural | 65 → 68 | closed_form_equivalent | `construction {"system": "butterworth4"}` | `(68 leaves; hand_derived_closed_form)` |
| `530b2f9f2b19` | system=fifth_order_symbolic | procedural | 88 → 93 | closed_form_equivalent | `construction {"system": "fifth_order_symbolic"}` | `(93 leaves; hand_derived_closed_form)` |

## cauchy_determinant

Ancestry group `reciprocal_determinants`; declared kinship to existing lineages: vandermonde_determinant (validation, generalization).

Phenomenon: A 2x2 Cauchy determinant: two reciprocal products collapse to a Vandermonde-type product.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `f7fd36f64518` | literal-2 | literal | 24 → 31 | closed_form_equivalent | `1/((a+p)*(b+q))-1/((a+q)*(b+p))` | `(b-a)*(q-p)/((a+p)*(a+q)*(b+p)*(b+q))` |
| `eadcf607cb24` | n=3,sum | procedural | 100 → 76 | closed_form_equivalent | `construction {"entries": "sum", "n": 3}` | `(76 leaves; hand_derived_closed_form)` |
| `9a04ae137ac4` | n=3,difference | procedural | 136 → 94 | closed_form_equivalent | `construction {"entries": "difference", "n": 3}` | `(94 leaves; hand_derived_closed_form)` |
| `d86171197768` | shifted_hilbert,n=4 | procedural | 248 → 35 | closed_form_equivalent | `construction {"entries": "one_variable_shift", "n": 4}` | `144 / (x * (x + 1)^2 * (x + 2)^3 * (x + 3)^4 * (x + 4)^3 * (x + 5)^2 * (x + 6))` |
| `d1d47f411301` | n=4,sum | procedural | 517 → 141 | closed_form_equivalent | `construction {"entries": "sum", "n": 4}` | `(141 leaves; hand_derived_closed_form)` |
| `37c3bfc39d3e` | n=4,difference | procedural | 709 → 173 | closed_form_equivalent | `construction {"entries": "difference", "n": 4}` | `(173 leaves; hand_derived_closed_form)` |
| `461677882ad7` | shifted_hilbert,n=5 | procedural | 1111 → 45 | closed_form_equivalent | `construction {"entries": "one_variable_shift", "n": 5}` | `82944 / (x * (x + 1)^2 * (x + 2)^3 * (x + 3)^4 * (x + 4)^5 * (x + 5)^4 * (x + 6)^3 * (x + 7)^2 * (x + 8))` |
| `b5c79924938d` | shifted_hilbert,n=6 | procedural | 5207 → 55 | closed_form_equivalent | `construction {"entries": "one_variable_shift", "n": 6}` | `1194393600 / (x * (x + 1)^2 * (x + 2)^3 * (x + 3)^4 * (x + 4)^5 * (x + 5)^6 * (x + 6)^5 * (x + 7)^4 * (x + 8)^3 * (x + 9)^2 * (x + 10))` |

## cayley_menger

Ancestry group `distance_geometry`; declared kinship to existing lineages: none declared.

Phenomenon: Heron's squared-area polynomial in squared side lengths (identity control).

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `ea40ffc6fd2d` | literal-heron | literal | 28 → 28 | identity_control | `2*(p*q+q*r+r*p)-p^2-q^2-r^2` | `(2*p*q+2*q*r+2*r*p-p^2-q^2-r^2)` |
| `155bfd7b0a8d` | triangle2d,anchored | procedural | 162 → 12 | factored_quotient_form | `construction {"frame": "anchored", "shape": "triangle2d"}` | `-4 * (x2 * y3 - x3 * y2)^2` |
| `f122e7e3b6ac` | triangle2d,full | procedural | 286 → 28 | factored_quotient_form | `construction {"frame": "full", "shape": "triangle2d"}` | `-4 * ((x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1))^2` |
| `773a04618271` | triangle3d,full | procedural | 412 → 81 | factored_quotient_form | `construction {"frame": "full", "shape": "triangle3d"}` | `(81 leaves; hand_derived_closed_form)` |
| `0500f4a45cd4` | collinear3,full | procedural | 586 → 1 | hidden_zero | `construction {"frame": "full", "shape": "collinear3"}` | `0` |
| `85af9c9db64a` | planar4,anchored | procedural | 1370 → 1 | hidden_zero | `construction {"frame": "anchored", "shape": "planar4"}` | `0` |
| `af9b96fa6544` | tetrahedron,anchored | procedural | 1961 → 32 | factored_quotient_form | `construction {"frame": "anchored", "shape": "tetrahedron"}` | `8 * (x2 * y3 * z4 - x2 * y4 * z3 - x3 * y2 * z4 + x3 * y4 * z2 + x4 * y2 * z3 - x4 * y3 * z2)^2` |
| `462678430821` | planar4,full | procedural | 2045 → 1 | hidden_zero | `construction {"frame": "full", "shape": "planar4"}` | `0` |
| `cabca64405d0` | tetrahedron,full | procedural | 2969 → 104 | factored_quotient_form | `construction {"frame": "full", "shape": "tetrahedron"}` | `(104 leaves; hand_derived_closed_form)` |

## cayley_transform

Ancestry group `matrix_rational_identities`; declared kinship to existing lineages: none declared.

Phenomenon: A Cayley-transform rotation column has unit norm.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `9bf509607899` | literal-2 | literal | 30 → 1 | hidden_constant | `((1-a^2)/(1+a^2))^2+(2*a/(1+a^2))^2` | `1` |
| `f2a6433a6a4e` | n=3,QtQ,entry=00 | procedural | 194 → 1 | hidden_constant | `construction {"entry": [0, 0], "n": 3, "quantity": "QtQ"}` | `1` |
| `9b063a365757` | n=4,Q,entry=12 | procedural | 337 → 90 | closed_form_equivalent | `construction {"entry": [1, 2], "n": 4, "quantity": "Q"}` | `(90 leaves; kernel_cancel_normal_form)` |
| `021d5e0d4df9` | n=4,Q,entry=00 | procedural | 340 → 130 | closed_form_equivalent | `construction {"entry": [0, 0], "n": 4, "quantity": "Q"}` | `(130 leaves; kernel_cancel_normal_form)` |
| `a7f796e769a6` | n=3,QtQ,entry=01 | procedural | 388 → 1 | hidden_constant | `construction {"entry": [0, 1], "n": 3, "quantity": "QtQ"}` | `0` |
| `aa090a06f830` | n=3,QtQ,entry=12 | procedural | 400 → 1 | hidden_constant | `construction {"entry": [1, 2], "n": 3, "quantity": "QtQ"}` | `0` |
| `b413fb7ef086` | n=4,QtQ,entry=00 | procedural | 1371 → 1 | hidden_constant | `construction {"entry": [0, 0], "n": 4, "quantity": "QtQ"}` | `1` |
| `402a0fad028a` | n=4,QtQ,entry=12 | procedural | 2697 → 1 | hidden_constant | `construction {"entry": [1, 2], "n": 4, "quantity": "QtQ"}` | `0` |

## ceva_menelaus_routh

Ancestry group `incidence_geometry`; declared kinship to existing lineages: none declared.

Phenomenon: A point dividing a segment in ratio r: recovering the ratio from its parameter.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `bd70fb575a39` | literal-ratio | literal | 19 → 1 | closed_form_equivalent | `(r/(1+r))/(1-r/(1+r))` | `r` |
| `a0c39bdb4e39` | variant=menelaus_normalized | procedural | 94 → 1 | hidden_constant | `construction {"variant": "menelaus_normalized"}` | `-1` |
| `5abac116e45b` | variant=van_aubel_normalized | procedural | 118 → 1 | hidden_constant | `construction {"variant": "van_aubel_normalized"}` | `0` |
| `5a1c103023cc` | variant=ceva_normalized | procedural | 132 → 1 | hidden_constant | `construction {"variant": "ceva_normalized"}` | `1` |
| `c7fa200f8f78` | variant=menelaus_symbolic | procedural | 280 → 1 | hidden_constant | `construction {"variant": "menelaus_symbolic"}` | `-1` |
| `eb326ed3120b` | variant=ceva_symbolic | procedural | 454 → 1 | hidden_constant | `construction {"variant": "ceva_symbolic"}` | `1` |
| `0d63b6bb1045` | variant=routh_normalized | procedural | 502 → 33 | closed_form_equivalent | `construction {"variant": "routh_normalized"}` | `(r * s * t - 1)^2 / ((r * s + r + 1) * (r * t + t + 1) * (s * t + s + 1))` |
| `a3c219457a10` | variant=routh_symbolic | procedural | 1367 → 33 | closed_form_equivalent | `construction {"variant": "routh_symbolic"}` | `(r * s * t - 1)^2 / ((r * s + r + 1) * (r * t + t + 1) * (s * t + s + 1))` |

## chu_vandermonde

Ancestry group `hypergeometric_summation`; declared kinship to existing lineages: none declared.

Phenomenon: Terminating Chu-Vandermonde sum with n=2.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `97cd4ab1079a` | literal-2 | literal | 21 → 20 | closed_form_equivalent | `1-2*b/c+b*(b+1)/(c*(c+1))` | `(c-b)*(c-b+1)/(c*(c+1))` |
| `52d16cc2b03a` | binomial_polynomials,n=10 | procedural | 335 → 43 | closed_form_equivalent | `construction {"form": "falling_factorials", "n": 10}` | `(43 leaves; hand_derived_closed_form)` |
| `330eb58a62d8` | binomial_polynomials,n=11 | procedural | 401 → 47 | closed_form_equivalent | `construction {"form": "falling_factorials", "n": 11}` | `(47 leaves; hand_derived_closed_form)` |
| `989f14201de0` | pochhammer,n=10 | procedural | 421 → 108 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 10}` | `(108 leaves; hand_derived_closed_form)` |
| `1da8d47c50a2` | binomial_polynomials,n=12 | procedural | 473 → 51 | closed_form_equivalent | `construction {"form": "falling_factorials", "n": 12}` | `(51 leaves; hand_derived_closed_form)` |
| `a304911dbf8f` | pochhammer,n=12 | procedural | 601 → 130 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 12}` | `(130 leaves; hand_derived_closed_form)` |
| `f43a593a84d8` | pochhammer,n=14 | procedural | 813 → 152 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 14}` | `(152 leaves; hand_derived_closed_form)` |
| `65b73c7682c7` | pochhammer,n=17 | procedural | 1192 → 185 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 17}` | `(185 leaves; hand_derived_closed_form)` |
| `c86cc9713867` | pochhammer,n=20 | procedural | 1641 → 218 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 20}` | `(218 leaves; hand_derived_closed_form)` |
| `16207e61d6f5` | pochhammer,n=24 | procedural | 2353 → 262 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 24}` | `(262 leaves; hand_derived_closed_form)` |
| `e8aedc5c9d38` | pochhammer,n=28 | procedural | 3193 → 306 | closed_form_equivalent | `construction {"form": "pochhammer", "n": 28}` | `(306 leaves; hand_derived_closed_form)` |

## composition_algebras

Ancestry group `quadratic_form_identities`; declared kinship to existing lineages: none declared.

Phenomenon: Norm multiplicativity in a Cayley-Dickson algebra; the product of norms is shorter.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a093c4b37dfa` | dim=2,factors=2,product_to_squares | procedural | 15 → 20 | expanded_required_form_larger | `(a1^2 + a2^2) * (b1^2 + b2^2)` | `(a1 * b1 - a2 * b2)^2 + (a1 * b2 + a2 * b1)^2` |
| `20d10ecd3227` | dim=2,factors=2,squares_to_product | procedural | 20 → 15 | closed_form_equivalent | `(a1 * b1 - a2 * b2)^2 + (a1 * b2 + a2 * b1)^2` | `(a1^2 + a2^2) * (b1^2 + b2^2)` |
| `1f09cd9d64f7` | weighted_binary_form | procedural | 23 → 19 | closed_form_equivalent | `n * (a1 * b2 + a2 * b1)^2 + (a1 * b1 - a2 * b2 * n)^2` | `(a2^2 * n + a1^2) * (b2^2 * n + b1^2)` |
| `514233658659` | dim=2,factors=3,squares_to_product | procedural | 46 → 22 | closed_form_equivalent | `(c1 * (a1 * b1 - a2 * b2) - c2 * (a1 * b2 + a2 * b1))^2 + (c1 * (a1 * b2 + a2 * b1) + c2 * (a1 * b1 - a2 * b2))^2` | `(a1^2 + a2^2) * (b1^2 + b2^2) * (c1^2 + c2^2)` |
| `a1b254895dfc` | dim=8,factors=2,product_to_squares | procedural | 51 → 245 | expanded_required_form_larger | `(a1^2 + a2^2 + a3^2 + a4^2 + a5^2 + a6^2 + a7^2 + a8^2) * (b1^2 + b2^2 + b3^2 + b4^2 + b5^2 + b6^2 + b7^2 + b8^2)` | `(245 leaves; hand_derived_closed_form)` |
| `e4b87b353246` | dim=4,factors=2,squares_to_product | procedural | 67 → 27 | closed_form_equivalent | `construction {"dimension": 4, "direction": "squares_to_product", "factors": 2}` | `(a1^2 + a2^2 + a3^2 + a4^2) * (b1^2 + b2^2 + b3^2 + b4^2)` |
| `9d95b2490af9` | dim=8,factors=2,squares_to_product | procedural | 245 → 51 | closed_form_equivalent | `construction {"dimension": 8, "direction": "squares_to_product", "factors": 2}` | `(a1^2 + a2^2 + a3^2 + a4^2 + a5^2 + a6^2 + a7^2 + a8^2) * (b1^2 + b2^2 + b3^2 + b4^2 + b5^2 + b6^2 + b7^2 + b8^2)` |
| `4be231ace03b` | dim=4,factors=3,squares_to_product | procedural | 283 → 40 | closed_form_equivalent | `construction {"dimension": 4, "direction": "squares_to_product", "factors": 3}` | `(a1^2 + a2^2 + a3^2 + a4^2) * (b1^2 + b2^2 + b3^2 + b4^2) * (c1^2 + c2^2 + c3^2 + c4^2)` |

## cross_ratio_invariance

Ancestry group `linear_fractional_iteration`; declared kinship to existing lineages: nested_rational (train, shared_theme).

Phenomenon: Composed Mobius images hide an invariant; every map parameter cancels.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `1d2c602a85e9` | depth=1,order=0132 | procedural | 117 → 25 | closed_form_equivalent | `construction {"maps": 1, "order": [0, 1, 3, 2]}` | `(w - z) * (x - y) / ((w - y) * (x - z))` |
| `b881702ebcee` | numeric_maps=2 | procedural | 253 → 25 | closed_form_equivalent | `construction {"numeric_maps": 2}` | `(w - y) * (x - z) / ((w - z) * (x - y))` |
| `aa9b7df0cc29` | depth=2,order=0132 | procedural | 293 → 25 | closed_form_equivalent | `construction {"maps": 2, "order": [0, 1, 3, 2]}` | `(w - z) * (x - y) / ((w - y) * (x - z))` |
| `bcce91043353` | numeric_maps=3 | procedural | 557 → 25 | closed_form_equivalent | `construction {"numeric_maps": 3}` | `(w - y) * (x - z) / ((w - z) * (x - y))` |
| `077ae903086b` | depth=3,order=0132 | procedural | 645 → 25 | closed_form_equivalent | `construction {"maps": 3, "order": [0, 1, 3, 2]}` | `(w - z) * (x - y) / ((w - y) * (x - z))` |
| `4fcaa5bf8900` | depth=3,order=0123 | procedural | 645 → 25 | closed_form_equivalent | `construction {"maps": 3, "order": [0, 1, 2, 3]}` | `(w - y) * (x - z) / ((w - z) * (x - y))` |
| `5db6bbce1190` | depth=3,order=0213 | procedural | 645 → 25 | closed_form_equivalent | `construction {"maps": 3, "order": [0, 2, 1, 3]}` | `(w - x) * (y - z) / ((w - z) * (y - x))` |
| `ff693c7eb21a` | numeric_maps=4 | procedural | 1165 → 25 | closed_form_equivalent | `construction {"numeric_maps": 4}` | `(w - y) * (x - z) / ((w - z) * (x - y))` |
| `994d740fa047` | depth=4,order=0213 | procedural | 1349 → 25 | closed_form_equivalent | `construction {"maps": 4, "order": [0, 2, 1, 3]}` | `(w - x) * (y - z) / ((w - z) * (y - x))` |
| `b9da0eb0400f` | depth=4,order=0123 | procedural | 1349 → 25 | closed_form_equivalent | `construction {"maps": 4, "order": [0, 1, 2, 3]}` | `(w - y) * (x - z) / ((w - z) * (x - y))` |
| `d6924941ae69` | depth=4,order=0132 | procedural | 1349 → 25 | closed_form_equivalent | `construction {"maps": 4, "order": [0, 1, 3, 2]}` | `(w - z) * (x - y) / ((w - y) * (x - z))` |

## degree_elevation

Ancestry group `computer_aided_geometry`; declared kinship to existing lineages: none declared.

Phenomenon: Degree elevation of a line segment to a quadratic Bezier curve.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `3de9cbd4a5dd` | literal-1 | literal | 25 → 11 | closed_form_equivalent | `(1-t)^2*p0+2*t*(1-t)*(p0+p1)/2+t^2*p1` | `(1-t)*p0+t*p1` |
| `29960a50b5be` | degree=4,elevations=1 | procedural | 103 → 50 | closed_form_equivalent | `construction {"degree": 4, "elevations": 1}` | `p0 * (1 - t)^4 + 4 * p1 * t * (1 - t)^3 + 6 * p2 * t^2 * (1 - t)^2 + 4 * p3 * t^3 * (1 - t) + p4 * t^4` |
| `52dabbef29b4` | degree=3,elevations=2 | procedural | 113 → 37 | closed_form_equivalent | `construction {"degree": 3, "elevations": 2}` | `p0 * (1 - t)^3 + 3 * p1 * t * (1 - t)^2 + 3 * p2 * t^2 * (1 - t) + p3 * t^3` |
| `c7c233aed6c3` | degree=2,elevations=4 | procedural | 141 → 24 | closed_form_equivalent | `construction {"degree": 2, "elevations": 4}` | `p0 * (1 - t)^2 + 2 * p1 * t * (1 - t) + p2 * t^2` |
| `81acca2cec90` | degree=6,elevations=1 | procedural | 149 → 76 | closed_form_equivalent | `construction {"degree": 6, "elevations": 1}` | `(76 leaves; hand_derived_closed_form)` |
| `e263f242a7bd` | degree=7,elevations=1 | procedural | 172 → 89 | closed_form_equivalent | `construction {"degree": 7, "elevations": 1}` | `(89 leaves; hand_derived_closed_form)` |
| `5286f45638ba` | degree=4,elevations=3 | procedural | 179 → 50 | closed_form_equivalent | `construction {"degree": 4, "elevations": 3}` | `p0 * (1 - t)^4 + 4 * p1 * t * (1 - t)^3 + 6 * p2 * t^2 * (1 - t)^2 + 4 * p3 * t^3 * (1 - t) + p4 * t^4` |
| `db71a41b7b8d` | degree=4,elevations=4 | procedural | 217 → 50 | closed_form_equivalent | `construction {"degree": 4, "elevations": 4}` | `p0 * (1 - t)^4 + 4 * p1 * t * (1 - t)^3 + 6 * p2 * t^2 * (1 - t)^2 + 4 * p3 * t^3 * (1 - t) + p4 * t^4` |
| `c2c95d7fcdd6` | degree=6,elevations=3 | procedural | 245 → 76 | closed_form_equivalent | `construction {"degree": 6, "elevations": 3}` | `(76 leaves; hand_derived_closed_form)` |
| `1191cbd8a607` | degree=7,elevations=3 | procedural | 278 → 89 | closed_form_equivalent | `construction {"degree": 7, "elevations": 3}` | `(89 leaves; hand_derived_closed_form)` |
| `f06db7f1438c` | degree=7,elevations=4 | procedural | 331 → 89 | closed_form_equivalent | `construction {"degree": 7, "elevations": 4}` | `(89 leaves; hand_derived_closed_form)` |

## discriminant_roots

Ancestry group `elimination_theory`; declared kinship to existing lineages: vandermonde_determinant (validation, special_case).

Phenomenon: Quadratic discriminant written in Vieta coefficients is a square of a root difference.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `5f22396b7c81` | literal-quadratic | literal | 10 → 7 | factored_quotient_form | `(r1+r2)^2-4*r1*r2` | `(r1-r2)^2` |
| `11b616f01892` | cubic_formula,numeric_roots | procedural | 15 → 11 | factored_quotient_form | `r3^2 * (r3 + 1)^2 - 4 * r3^3` | `r3^2 * (1 - r3)^2` |
| `60447a739962` | cubic_sylvester,numeric_roots | procedural | 18 → 11 | factored_quotient_form | `-(4 * r3^3 - r3^2 * (r3 + 1)^2)` | `r3^2 * (1 - r3)^2` |
| `8681be0feac5` | depressed_cubic,numeric_roots | procedural | 26 → 20 | factored_quotient_form | `-27 * r2^2 * (-r2 - 1)^2 - 4 * (r2 * (-r2 - 1) - 1)^3` | `(1 - r2)^2 * (r2 + 2)^2 * (2 * r2 + 1)^2` |
| `e7f35402068a` | cubic_formula | procedural | 75 → 22 | factored_quotient_form | `construction {"formula": "cubic_formula", "numeric_roots": false}` | `(r1 - r2)^2 * (r1 - r3)^2 * (r2 - r3)^2` |
| `87f4957d71d0` | quartic_sylvester,numeric_roots | procedural | 78 → 28 | factored_quotient_form | `construction {"formula": "quartic_sylvester", "numeric_roots": true}` | `r3^2 * r4^2 * (1 - r3)^2 * (r3 - r4)^2 * (1 - r4)^2` |
| `c39625df3e91` | cubic_sylvester | procedural | 78 → 22 | factored_quotient_form | `construction {"formula": "cubic_sylvester", "numeric_roots": false}` | `(r1 - r2)^2 * (r1 - r3)^2 * (r2 - r3)^2` |
| `af664fad1c89` | quartic_sylvester | procedural | 566 → 43 | factored_quotient_form | `construction {"formula": "quartic_sylvester", "numeric_roots": false}` | `(r1 - r2)^2 * (r1 - r3)^2 * (r1 - r4)^2 * (r2 - r3)^2 * (r2 - r4)^2 * (r3 - r4)^2` |

## dodgson_condensation

Ancestry group `determinant_algorithms`; declared kinship to existing lineages: determinant_identities (validation, shared_theme).

Phenomenon: Dodgson condensation of a 3x3 matrix: the central entry divides exactly.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `7397012abab8` | literal-3 | literal | 40 → 28 | closed_form_equivalent | `((a*f-b*d)*(f*k-g*j)-(b*g-c*f)*(d*j-f*h))/f` | `a*f*k-a*g*j-b*d*k+b*g*h+c*d*j-c*f*h` |
| `30531a6d4fd9` | toeplitz,n=4 | procedural | 113 → 102 | polynomial_endpoint | `construction {"matrix": "toeplitz", "n": 4}` | `(102 leaves; leibniz_expansion)` |
| `ed140af7c9a1` | symmetric,n=4 | procedural | 128 → 111 | polynomial_endpoint | `construction {"matrix": "symmetric", "n": 4}` | `(111 leaves; leibniz_expansion)` |
| `1cfab7facb1b` | generic,n=4 | procedural | 171 → 133 | polynomial_endpoint | `construction {"matrix": "generic", "n": 4}` | `(133 leaves; leibniz_expansion)` |
| `908f58da7557` | toeplitz,n=5 | procedural | 375 → 437 | polynomial_endpoint | `construction {"matrix": "toeplitz", "n": 5}` | `(437 leaves; leibniz_expansion)` |
| `362bc5ca85b4` | pentadiagonal,n=5 | procedural | 404 → 177 | polynomial_endpoint | `construction {"matrix": "pentadiagonal", "n": 5}` | `(177 leaves; leibniz_expansion)` |
| `643711e076aa` | hankel,n=5 | procedural | 418 → 437 | polynomial_endpoint | `construction {"matrix": "hankel", "n": 5}` | `(437 leaves; leibniz_expansion)` |
| `e99d0427f0bc` | symmetric,n=5 | procedural | 464 → 546 | polynomial_endpoint | `construction {"matrix": "symmetric", "n": 5}` | `(546 leaves; leibniz_expansion)` |
| `7a21ef15254c` | hankel,n=6 | procedural | 1385 → 2023 | polynomial_endpoint | `construction {"matrix": "hankel", "n": 6}` | `(2023 leaves; leibniz_expansion)` |

## eikonal_shuffle

Ancestry group `scattering_amplitudes`; declared kinship to existing lineages: propagator_channels (train, shared_theme).

Phenomenon: Two-particle eikonal identity.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `2f8f2f135f9f` | literal-2 | literal | 19 → 7 | closed_form_equivalent | `1/(a*(a+b))+1/(b*(a+b))` | `1/(a*b)` |
| `83b90ca241ad` | shuffle,2x2 | procedural | 133 → 17 | closed_form_equivalent | `construction {"kind": "shuffle", "sizes": [2, 2]}` | `1 / (a * f * (a + b) * (f + g))` |
| `d99acd69bb32` | shuffle,1x4 | procedural | 151 → 25 | closed_form_equivalent | `construction {"kind": "shuffle", "sizes": [1, 4]}` | `1 / (a * f * (f + g) * (f + g + h) * (f + g + h + k))` |
| `7fbbc7f684d2` | shuffle,2x3 | procedural | 301 → 23 | closed_form_equivalent | `construction {"kind": "shuffle", "sizes": [2, 3]}` | `1 / (a * f * (a + b) * (f + g) * (f + g + h))` |
| `5d37e4a0a101` | symmetric,n=4 | procedural | 529 → 13 | closed_form_equivalent | `construction {"kind": "full_symmetrization", "n": 4}` | `1 / (a * b * c * d)` |
| `8b47799a8840` | shuffle,2x4 | procedural | 586 → 30 | closed_form_equivalent | `construction {"kind": "shuffle", "sizes": [2, 4]}` | `1 / (a * f * (a + b) * (f + g) * (f + g + h) * (f + g + h + k))` |
| `9ae57a07f296` | shuffle,3x3 | procedural | 781 → 29 | closed_form_equivalent | `construction {"kind": "shuffle", "sizes": [3, 3]}` | `1 / (a * f * (a + b) * (a + b + c) * (f + g) * (f + g + h))` |
| `fdc5f548c46c` | symmetric,n=5 | procedural | 3601 → 16 | closed_form_equivalent | `construction {"kind": "full_symmetrization", "n": 5}` | `1 / (a * b * c * d * f)` |

## elliptic_doubling

Ancestry group `rational_map_iteration`; declared kinship to existing lineages: nested_rational (train, shared_theme).

Phenomenon: x-only doubling written via the slope; iterated, the input nests five copies per level.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `f8760fd5a80d` | weierstrass_b_only,k=1 | procedural | 18 → 19 | closed_form_equivalent | `9 * x^4 / (4 * (x^3 + b)) - 2 * x` | `(x^4 - 8 * b * x) / (4 * (x^3 + b))` |
| `40cc0922fab6` | literal-weierstrass | literal | 27 → 31 | closed_form_equivalent | `(3*x^2+a)^2/(4*(x^3+a*x+b))-2*x` | `(x^4-2*a*x^2-8*b*x+a^2)/(4*(x^3+a*x+b))` |
| `4862787fee73` | weierstrass_b_only,k=2 | procedural | 66 → 69 | closed_form_equivalent | `construction {"curve": "weierstrass_b_only", "doublings": 2}` | `((x^4 - 8 * b * x)^4 / (256 * (x^3 + b)^4) - 2 * b * (x^4 - 8 * b * x) / (x^3 + b)) / (4 * (b + (x^4 - 8 * b * x)^3 / (64 * (x^3 + b)^3)))` |
| `0ba82c89d1a9` | weierstrass,k=2 | procedural | 128 → 174 | closed_form_equivalent | `construction {"curve": "weierstrass", "doublings": 2}` | `(174 leaves; hand_derived_closed_form_composed)` |
| `03e1b6e7ada5` | weierstrass_b_only,k=3 | procedural | 208 → 219 | closed_form_equivalent | `construction {"curve": "weierstrass_b_only", "doublings": 3}` | `(219 leaves; hand_derived_closed_form_composed)` |
| `afc1e71917ab` | montgomery,k=2 | procedural | 237 → 98 | closed_form_equivalent | `construction {"curve": "montgomery", "doublings": 2}` | `(98 leaves; hand_derived_closed_form_composed)` |
| `5260f0396f32` | weierstrass,k=3 | procedural | 529 → 889 | closed_form_equivalent | `construction {"curve": "weierstrass", "doublings": 3}` | `(889 leaves; hand_derived_closed_form_composed)` |
| `f58af0bd2f37` | montgomery,k=3 | procedural | 1444 → 414 | closed_form_equivalent | `construction {"curve": "montgomery", "doublings": 3}` | `(414 leaves; hand_derived_closed_form_composed)` |

## enzyme_kinetics

Ancestry group `chemical_kinetics`; declared kinship to existing lineages: nested_rational (train, shared_theme).

Phenomenon: Steady-state enzyme rate laws: saturation fractions nest quotients that reduce to a rate law.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `7841caf92f86` | mechanism=cancelled_modifier | procedural | 16 → 9 | closed_form_equivalent | `e0 * k2 * s / (km * (s / km + 1))` | `e0 * k2 * s / (km + s)` |
| `2552a52f4792` | literal-mm | literal | 19 → 13 | closed_form_equivalent | `k2*(e0-e0/(1+k1*s/(m1+k2)))` | `k2*e0*k1*s/(k1*s+m1+k2)` |
| `123ade2c581c` | mechanism=competitive | procedural | 21 → 17 | closed_form_equivalent | `e0 * k2 * s / (km * (i / ki + s / km + 1))` | `e0 * k2 * s / (km * (i / ki + 1) + s)` |
| `3f90f1e14a31` | mechanism=lineweaver_burk | procedural | 21 → 9 | closed_form_equivalent | `1 / (km / (e0 * k2 * s) + 1 / (e0 * k2))` | `e0 * k2 * s / (km + s)` |
| `94fe41b963e6` | mechanism=uncompetitive | procedural | 23 → 17 | closed_form_equivalent | `e0 * k2 * s / (km * (s * (i / ki + 1) / km + 1))` | `e0 * k2 * s / (s * (i / ki + 1) + km)` |
| `ed3d9d8a4140` | mechanism=substrate_inhibition | procedural | 26 → 16 | closed_form_equivalent | `e0 * k2 * s / (km * (s^2 / (ki * km) + s / km + 1))` | `e0 * k2 * s / (s^2 / ki + km + s)` |
| `03c978d7f6fa` | mechanism=mixed | procedural | 28 → 25 | closed_form_equivalent | `e0 * k2 * s / (km * (s * (i / kj + 1) / km + i / ki + 1))` | `e0 * k2 * s / (km * (i / ki + 1) + s * (i / kj + 1))` |
| `83c24fda60e9` | mechanism=reversible | procedural | 30 → 24 | closed_form_equivalent | `e0 * (s * vf / km - p * vr / kp) / (s / km + p / kp + 1)` | `e0 * (kp * s * vf - km * p * vr) / (km * kp + km * p + kp * s)` |

## half_angle_addition

Ancestry group `rational_parametrizations`; declared kinship to existing lineages: continued_fraction_coordinates (test, shared_theme).

Phenomenon: Cosine of a sum in tangent half-angle coordinates: one common denominator.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `878d028b1239` | literal-2 | literal | 48 → 35 | common_denominator_form | `(1-a^2)/(1+a^2)*(1-b^2)/(1+b^2)-2*a/(1+a^2)*2*b/(1+b^2)` | `((1-a^2)*(1-b^2)-4*a*b)/((1+a^2)*(1+b^2))` |
| `6904d71b2b3b` | multiple_cos,k=5 | procedural | 328 → 35 | common_denominator_form | `construction {"multiple": 5}` | `(45 * t^8 - t^10 - 210 * t^6 + 210 * t^4 - 45 * t^2 + 1) / (t^2 + 1)^5` |
| `2d03e46ba560` | sin,angles=5 | procedural | 570 → 284 | common_denominator_form | `construction {"angles": 5, "function": "sin"}` | `(284 leaves; hand_derived_closed_form)` |
| `6170fcff30d4` | cos,angles=5 | procedural | 570 → 284 | common_denominator_form | `construction {"angles": 5, "function": "cos"}` | `(284 leaves; hand_derived_closed_form)` |
| `1f2b8914f218` | multiple_cos,k=6 | procedural | 682 → 38 | common_denominator_form | `construction {"multiple": 6}` | `(t^12 - 66 * t^10 + 495 * t^8 - 924 * t^6 + 495 * t^4 - 66 * t^2 + 1) / (t^2 + 1)^6` |
| `8869941fe7f8` | sin,angles=6 | procedural | 1166 → 551 | common_denominator_form | `construction {"angles": 6, "function": "sin"}` | `(551 leaves; hand_derived_closed_form)` |
| `b49930d218e0` | cos,angles=6 | procedural | 1166 → 551 | common_denominator_form | `construction {"angles": 6, "function": "cos"}` | `(551 leaves; hand_derived_closed_form)` |
| `42eb3e15bab8` | sin,angles=7 | procedural | 2358 → 1078 | common_denominator_form | `construction {"angles": 7, "function": "sin"}` | `(1078 leaves; hand_derived_closed_form)` |
| `88b27881d3c0` | cos,angles=7 | procedural | 2358 → 1078 | common_denominator_form | `construction {"angles": 7, "function": "cos"}` | `(1078 leaves; hand_derived_closed_form)` |
| `8f65381053c3` | sin,angles=8 | procedural | 4742 → 2125 | common_denominator_form | `construction {"angles": 8, "function": "sin"}` | `(2125 leaves; hand_derived_closed_form)` |
| `e24aa1354e60` | cos,angles=8 | procedural | 4742 → 2125 | common_denominator_form | `construction {"angles": 8, "function": "cos"}` | `(2125 leaves; hand_derived_closed_form)` |

## implicit_derivatives

Ancestry group `differential_invariants`; declared kinship to existing lineages: rational_differentiation (train, shared_theme).

Phenomenon: Second derivative on the circle x^2+y^2=1, before using the curve equation.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `560af0a75755` | literal-circle | literal | 14 → 12 | common_denominator_form | `-(1+(-x/y)^2)/y` | `-(x^2+y^2)/y^3` |
| `ae4b01461395` | conic_general,order=2 | procedural | 87 → 63 | common_denominator_form | `construction {"curve": "conic_general", "order": 2}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope']` | `(63 leaves; hand_derived_closed_form)` |
| `7a0e9b4384fb` | lemniscate,order=2 | procedural | 156 → 118 | common_denominator_form | `construction {"curve": "lemniscate", "order": 2}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope']` | `(118 leaves; hand_derived_closed_form)` |
| `6420c95f2dd3` | trifolium_like,order=2 | procedural | 173 → 127 | common_denominator_form | `construction {"curve": "trifolium_like", "order": 2}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope']` | `(127 leaves; hand_derived_closed_form)` |
| `35a7ed5592f7` | conic_general,order=3 | procedural | 547 → 503 | common_denominator_form | `construction {"curve": "conic_general", "order": 3}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope', 'total_derivative_along_curve']` | `(503 leaves; kernel_cancel_normal_form)` |
| `d564fa4372f9` | folium,order=3 | procedural | 624 → 165 | common_denominator_form | `construction {"curve": "folium", "order": 3}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope', 'total_derivative_along_curve']` | `(165 leaves; kernel_cancel_normal_form)` |
| `2990642a232f` | lemniscate,order=3 | procedural | 1202 → 412 | common_denominator_form | `construction {"curve": "lemniscate", "order": 3}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope', 'total_derivative_along_curve']` | `(412 leaves; kernel_cancel_normal_form)` |
| `068fabfdcd0a` | trifolium_like,order=3 | procedural | 1329 → 669 | common_denominator_form | `construction {"curve": "trifolium_like", "order": 3}; ops ['partial_derivatives_of_curve', 'chain_rule_with_substituted_slope', 'total_derivative_along_curve']` | `(669 leaves; kernel_cancel_normal_form)` |

## incidence_theorems

Ancestry group `incidence_geometry`; declared kinship to existing lineages: determinant_zero (train, shared_theme).

Phenomenon: Three points on one line y=m*x+s: the collinearity determinant vanishes.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `77ad5b5672b7` | literal-line | literal | 32 → 1 | hidden_zero | `a*((m*b+s)-(m*c+s))-b*((m*a+s)-(m*c+s))+c*((m*a+s)-(m*b+s))` | `0` |
| `1a2bcf8a44c1` | config=pappus_axes | procedural | 250 → 1 | hidden_zero | `construction {"configuration": "pappus_axes"}` | `0` |
| `1f31eb8867ad` | config=pappus_numeric | procedural | 616 → 1 | hidden_zero | `construction {"configuration": "pappus_numeric"}` | `0` |
| `58d18e951bef` | config=desargues_homogeneous | procedural | 634 → 1 | hidden_zero | `construction {"configuration": "desargues_homogeneous"}` | `0` |
| `ddb7b4a67148` | config=pappus_axes_shifted | procedural | 658 → 1 | hidden_zero | `construction {"configuration": "pappus_axes_shifted"}` | `0` |
| `49ba7d7bf8a9` | config=pappus_slanted | procedural | 880 → 1 | hidden_zero | `construction {"configuration": "pappus_slanted"}` | `0` |
| `86013ce6b4b1` | config=desargues_numeric | procedural | 1014 → 1 | hidden_zero | `construction {"configuration": "desargues_numeric"}` | `0` |
| `33e43586594a` | config=desargues_affine | procedural | 1054 → 1 | hidden_zero | `construction {"configuration": "desargues_affine"}` | `0` |

## integer_pole_fractions

Ancestry group `partial_fractions_numeric`; declared kinship to existing lineages: propagator_channels (train, same_mechanism), authored:p01 (authored_v4, same_mechanism).

Phenomenon: Partial fractions with integer poles introduce rational residues.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `393768614724` | literal-3 | literal | 17 → 26 | partial_fraction_form | `x/((x-1)*(x-2)*(x-3))` | `1/(2*(x-1))-2/(x-2)+3/(2*(x-3))` |
| `a9a73bce0a90` | poles=4,to_partial | procedural | 22 → 33 | partial_fraction_form | `x / ((x - 4) * (x - 3) * (x - 2) * (x - 1))` | `2 / (3 * (x - 4)) - 3 / (2 * (x - 3)) + 1 / (x - 2) - 1 / (6 * (x - 1))` |
| `b954dc2ab0fb` | poles=4,to_quotient | procedural | 33 → 22 | closed_form_equivalent | `2 / (3 * (x - 4)) - 3 / (2 * (x - 3)) + 1 / (x - 2) - 1 / (6 * (x - 1))` | `x / ((x - 4) * (x - 3) * (x - 2) * (x - 1))` |
| `0987fa72c9f4` | poles=5,to_quotient | procedural | 46 → 29 | closed_form_equivalent | `25 / (24 * (x - 5)) - 8 / (3 * (x - 4)) + 9 / (4 * (x - 3)) - 2 / (3 * (x - 2)) + 1 / (24 * (x - 1))` | `x^2 / ((x - 5) * (x - 4) * (x - 3) * (x - 2) * (x - 1))` |
| `69d30b1381c4` | poles=11,to_partial | procedural | 59 → 100 | partial_fraction_form | `x^5 / ((x - 11) * (x - 10) * (x - 9) * (x - 8) * (x - 7) * (x - 6) * (x - 5) * (x - 4) * (x - 3) * (x - 2) * (x - 1))` | `(100 leaves; hand_derived_closed_form)` |
| `a057c3ae8742` | poles=8,to_quotient | procedural | 73 → 44 | closed_form_equivalent | `construction {"direction": "to_quotient", "numerator_degree": 3, "poles": 8}` | `x^3 / ((x - 8) * (x - 7) * (x - 6) * (x - 5) * (x - 4) * (x - 3) * (x - 2) * (x - 1))` |
| `2f891d2647d8` | poles=11,to_quotient | procedural | 100 → 59 | closed_form_equivalent | `construction {"direction": "to_quotient", "numerator_degree": 5, "poles": 11}` | `x^5 / ((x - 11) * (x - 10) * (x - 9) * (x - 8) * (x - 7) * (x - 6) * (x - 5) * (x - 4) * (x - 3) * (x - 2) * (x - 1))` |
| `657ae53c25ac` | poles=12,to_quotient | procedural | 109 → 64 | closed_form_equivalent | `construction {"direction": "to_quotient", "numerator_degree": 5, "poles": 12}` | `x^5 / ((x - 12) * (x - 11) * (x - 10) * (x - 9) * (x - 8) * (x - 7) * (x - 6) * (x - 5) * (x - 4) * (x - 3) * (x - 2) * (x - 1))` |

## ising_transfer_matrix

Ancestry group `statistical_mechanics`; declared kinship to existing lineages: none declared.

Phenomenon: A brute-force configuration sum equals a transfer-matrix trace in product or power-sum form.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `1e04bb53113d` | N=7,field | procedural | 105 → 80 | closed_form_equivalent | `construction {"boundary": "field", "spins": 7}` | `(80 leaves; hand_derived_closed_form)` |
| `2d30b8eb105d` | N=5,open | procedural | 161 → 22 | closed_form_equivalent | `construction {"boundary": "open", "spins": 5}` | `2 * (w1 + 1 / w1) * (w2 + 1 / w2) * (w3 + 1 / w3) * (w4 + 1 / w4)` |
| `64c6b0659bef` | N=5,periodic | procedural | 193 → 63 | closed_form_equivalent | `construction {"boundary": "periodic", "spins": 5}` | `(63 leaves; hand_derived_closed_form)` |
| `ae5577616baf` | N=6,open | procedural | 385 → 27 | closed_form_equivalent | `construction {"boundary": "open", "spins": 6}` | `2 * (w1 + 1 / w1) * (w2 + 1 / w2) * (w3 + 1 / w3) * (w4 + 1 / w4) * (w5 + 1 / w5)` |
| `0bc98fbddba7` | N=6,periodic | procedural | 449 → 75 | closed_form_equivalent | `construction {"boundary": "periodic", "spins": 6}` | `(75 leaves; hand_derived_closed_form)` |
| `6a6a3b9ef407` | N=7,open | procedural | 897 → 32 | closed_form_equivalent | `construction {"boundary": "open", "spins": 7}` | `2 * (w1 + 1 / w1) * (w2 + 1 / w2) * (w3 + 1 / w3) * (w4 + 1 / w4) * (w5 + 1 / w5) * (w6 + 1 / w6)` |
| `798b00297570` | N=7,periodic | procedural | 1025 → 87 | closed_form_equivalent | `construction {"boundary": "periodic", "spins": 7}` | `(87 leaves; hand_derived_closed_form)` |
| `aca07f71c780` | N=8,open | procedural | 2049 → 37 | closed_form_equivalent | `construction {"boundary": "open", "spins": 8}` | `2 * (w1 + 1 / w1) * (w2 + 1 / w2) * (w3 + 1 / w3) * (w4 + 1 / w4) * (w5 + 1 / w5) * (w6 + 1 / w6) * (w7 + 1 / w7)` |
| `e083f618c9ed` | N=8,periodic | procedural | 2305 → 99 | closed_form_equivalent | `construction {"boundary": "periodic", "spins": 8}` | `(99 leaves; hand_derived_closed_form)` |
| `65a4a110109f` | N=9,open | procedural | 4609 → 42 | closed_form_equivalent | `construction {"boundary": "open", "spins": 9}` | `2 * (w1 + 1 / w1) * (w2 + 1 / w2) * (w3 + 1 / w3) * (w4 + 1 / w4) * (w5 + 1 / w5) * (w6 + 1 / w6) * (w7 + 1 / w7) * (w8 + 1 / w8)` |
| `a5d19ab13267` | N=9,periodic | procedural | 5121 → 111 | closed_form_equivalent | `construction {"boundary": "periodic", "spins": 9}` | `(111 leaves; hand_derived_closed_form)` |

## jacobi_kinetic_energy

Ancestry group `mechanics`; declared kinship to existing lineages: none declared.

Phenomenon: Kinetic energy in Jacobi coordinates: reduced masses and centre-of-mass quotients cancel.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `3e888bcb584d` | bodies=2,dims=3 | procedural | 109 → 35 | closed_form_equivalent | `construction {"bodies": 2, "dimensions": 3}` | `(m1 * v1^2 + m1 * w1^2 + m1 * z1^2 + m2 * v2^2 + m2 * w2^2 + m2 * z2^2) / 2` |
| `7a00af53b9b1` | bodies=4,dims=1 | procedural | 115 → 25 | closed_form_equivalent | `construction {"bodies": 4, "dimensions": 1}` | `(m1 * v1^2 + m2 * v2^2 + m3 * v3^2 + m4 * v4^2) / 2` |
| `03b824647fe5` | bodies=3,dims=2 | procedural | 145 → 35 | closed_form_equivalent | `construction {"bodies": 3, "dimensions": 2}` | `(m1 * v1^2 + m1 * w1^2 + m2 * v2^2 + m2 * w2^2 + m3 * v3^2 + m3 * w3^2) / 2` |
| `7433c1d2e3b8` | bodies=3,dims=3 | procedural | 217 → 50 | closed_form_equivalent | `construction {"bodies": 3, "dimensions": 3}` | `(m1 * v1^2 + m1 * w1^2 + m1 * z1^2 + m2 * v2^2 + m2 * w2^2 + m2 * z2^2 + m3 * v3^2 + m3 * w3^2 + m3 * z3^2) / 2` |
| `a56e598caa6f` | bodies=6,dims=1 | procedural | 217 → 35 | closed_form_equivalent | `construction {"bodies": 6, "dimensions": 1}` | `(m1 * v1^2 + m2 * v2^2 + m3 * v3^2 + m4 * v4^2 + m5 * v5^2 + m6 * v6^2) / 2` |
| `bad746fbb4f2` | bodies=4,dims=2 | procedural | 229 → 45 | closed_form_equivalent | `construction {"bodies": 4, "dimensions": 2}` | `(m1 * v1^2 + m1 * w1^2 + m2 * v2^2 + m2 * w2^2 + m3 * v3^2 + m3 * w3^2 + m4 * v4^2 + m4 * w4^2) / 2` |
| `dd9c614e66cb` | bodies=7,dims=1 | procedural | 277 → 40 | closed_form_equivalent | `construction {"bodies": 7, "dimensions": 1}` | `(m1 * v1^2 + m2 * v2^2 + m3 * v3^2 + m4 * v4^2 + m5 * v5^2 + m6 * v6^2 + m7 * v7^2) / 2` |
| `d416c64788b7` | bodies=5,dims=2 | procedural | 325 → 55 | closed_form_equivalent | `construction {"bodies": 5, "dimensions": 2}` | `(m1 * v1^2 + m1 * w1^2 + m2 * v2^2 + m2 * w2^2 + m3 * v3^2 + m3 * w3^2 + m4 * v4^2 + m4 * w4^2 + m5 * v5^2 + m5 * w5^2) / 2` |
| `27a2338a689d` | bodies=4,dims=3 | procedural | 343 → 65 | closed_form_equivalent | `construction {"bodies": 4, "dimensions": 3}` | `(65 leaves; hand_derived_closed_form)` |
| `f4086e50a429` | bodies=8,dims=1 | procedural | 343 → 45 | closed_form_equivalent | `construction {"bodies": 8, "dimensions": 1}` | `(m1 * v1^2 + m2 * v2^2 + m3 * v3^2 + m4 * v4^2 + m5 * v5^2 + m6 * v6^2 + m7 * v7^2 + m8 * v8^2) / 2` |
| `5a24ad8e3f56` | bodies=5,dims=3 | procedural | 487 → 80 | closed_form_equivalent | `construction {"bodies": 5, "dimensions": 3}` | `(80 leaves; hand_derived_closed_form)` |

## lagrange_binet_cauchy

Ancestry group `quadratic_form_identities`; declared kinship to existing lineages: none declared.

Phenomenon: Sum of squared 2x2 minors versus a Gram determinant.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `042d351c1e3a` | lagrange,n=5,minors_to_gram | procedural | 101 → 54 | gram_form | `construction {"direction": "minors_to_gram", "identity": "lagrange", "n": 5}` | `(a1^2 + a2^2 + a3^2 + a4^2 + a5^2) * (b1^2 + b2^2 + b3^2 + b4^2 + b5^2) - (a1 * b1 + a2 * b2 + a3 * b3 + a4 * b4 + a5 * b5)^2` |
| `6dd37519336f` | binet_cauchy,n=4 | procedural | 103 → 56 | gram_form | `construction {"identity": "binet_cauchy", "n": 4}` | `(56 leaves; hand_derived_closed_form)` |
| `b601ce821f1a` | lagrange,n=11,gram_to_minors | procedural | 108 → 551 | expanded_required_form_larger | `construction {"direction": "gram_to_minors", "identity": "lagrange", "n": 11}` | `(551 leaves; hand_derived_closed_form)` |
| `326899f0776f` | binet_cauchy,n=5 | procedural | 171 → 68 | gram_form | `construction {"identity": "binet_cauchy", "n": 5}` | `(68 leaves; hand_derived_closed_form)` |
| `7fc68ee59a66` | lagrange,n=7,minors_to_gram | procedural | 211 → 72 | gram_form | `construction {"direction": "minors_to_gram", "identity": "lagrange", "n": 7}` | `(72 leaves; hand_derived_closed_form)` |
| `ca30d7a5fae1` | binet_cauchy,n=6 | procedural | 256 → 80 | gram_form | `construction {"identity": "binet_cauchy", "n": 6}` | `(80 leaves; hand_derived_closed_form)` |
| `64a76edb0619` | lagrange,n=8,minors_to_gram | procedural | 281 → 81 | gram_form | `construction {"direction": "minors_to_gram", "identity": "lagrange", "n": 8}` | `(81 leaves; hand_derived_closed_form)` |
| `500953ec60e0` | binet_cauchy,n=7 | procedural | 358 → 92 | gram_form | `construction {"identity": "binet_cauchy", "n": 7}` | `(92 leaves; hand_derived_closed_form)` |
| `cf2dea107ebd` | lagrange,n=9,minors_to_gram | procedural | 361 → 90 | gram_form | `construction {"direction": "minors_to_gram", "identity": "lagrange", "n": 9}` | `(90 leaves; hand_derived_closed_form)` |
| `21ef817a04bf` | binet_cauchy,n=8 | procedural | 477 → 104 | gram_form | `construction {"identity": "binet_cauchy", "n": 8}` | `(104 leaves; hand_derived_closed_form)` |
| `75bb2326977a` | lagrange,n=11,minors_to_gram | procedural | 551 → 108 | gram_form | `construction {"direction": "minors_to_gram", "identity": "lagrange", "n": 11}` | `(108 leaves; hand_derived_closed_form)` |

## logderiv_riccati

Ancestry group `differential_invariants`; declared kinship to existing lineages: rational_differentiation (train, shared_theme).

Phenomenon: Riccati combination y'+y^2 for the logarithmic derivative of (x-a)(x-b).

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `5eac7a8ecfa4` | literal-2 | literal | 36 → 16 | closed_form_equivalent | `-1/(x-a)^2-1/(x-b)^2+(1/(x-a)+1/(x-b))^2` | `2/((x-a)*(x-b))` |
| `af71273b4600` | multiplicities=(2, 1) | procedural | 45 → 45 | closed_form_equivalent | `(6 * x - 4 * a - 2 * b) / (a^2 * x - a^2 * b + 2 * a * b * x - 2 * a * x^2 - b * x^2 + x^3)` | `(6 * x - 4 * a - 2 * b) / (a^2 * x - a^2 * b + 2 * a * b * x - 2 * a * x^2 - b * x^2 + x^3)` |
| `2ad01fc6cb0f` | multiplicities=(2, 1, 1) | procedural | 113 → 113 | closed_form_equivalent | `construction {"multiplicities": [2, 1, 1], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(113 leaves; hand_derived_closed_form)` |
| `8896ea9d4b05` | multiplicities=(1, 1, 1, 1) | procedural | 142 → 142 | closed_form_equivalent | `construction {"multiplicities": [1, 1, 1, 1], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(142 leaves; hand_derived_closed_form)` |
| `883adceedd64` | multiplicities=(3, 2, 1) | procedural | 331 → 331 | closed_form_equivalent | `construction {"multiplicities": [3, 2, 1], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(331 leaves; hand_derived_closed_form)` |
| `21d843aeb276` | multiplicities=(1, 1, 1, 1, 1) | procedural | 350 → 350 | closed_form_equivalent | `construction {"multiplicities": [1, 1, 1, 1, 1], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(350 leaves; hand_derived_closed_form)` |
| `8c973a46c2d5` | multiplicities=(2, 2, 1, 1) | procedural | 506 → 506 | closed_form_equivalent | `construction {"multiplicities": [2, 2, 1, 1], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(506 leaves; hand_derived_closed_form)` |
| `3013dc19013d` | multiplicities=(3, 3, 2) | procedural | 845 → 845 | closed_form_equivalent | `construction {"multiplicities": [3, 3, 2], "numeric_roots": false}; ops ['expand_polynomial', 'differentiate_log_derivative']` | `(845 leaves; hand_derived_closed_form)` |

## matrix_powers

Ancestry group `matrix_rational_identities`; declared kinship to existing lineages: none declared.

Phenomenon: Cayley-Hamilton for a symbolic 3x3 matrix: the characteristic combination vanishes.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `2d89dc53d72b` | cayley_hamilton_3x3,generic,entry=00 | procedural | 104 → 1 | hidden_zero | `construction {"entry": [0, 0], "matrix": "generic"}` | `0` |
| `520ce948c804` | power=6,entry=01 | procedural | 187 → 38 | invariant_form | `construction {"entry": [0, 1], "power": 6}` | `b * ((a + f)^5 - 4 * (a * f - b * c) * (a + f)^3 + 3 * (a * f - b * c)^2 * (a + f))` |
| `5fa8bd761cbf` | power=6,entry=00 | procedural | 187 → 80 | invariant_form | `construction {"entry": [0, 0], "power": 6}` | `(80 leaves; hand_derived_closed_form)` |
| `ad38e6150bec` | power=7,entry=00 | procedural | 379 → 99 | invariant_form | `construction {"entry": [0, 0], "power": 7}` | `(99 leaves; hand_derived_closed_form)` |
| `d48e1980f28b` | power=7,entry=01 | procedural | 379 → 52 | invariant_form | `construction {"entry": [0, 1], "power": 7}` | `b * ((a + f)^6 - 5 * (a * f - b * c) * (a + f)^4 + 6 * (a * f - b * c)^2 * (a + f)^2 - (a * f - b * c)^3)` |
| `7b2f2e5432f0` | power=8,entry=01 | procedural | 763 → 55 | invariant_form | `construction {"entry": [0, 1], "power": 8}` | `b * ((a + f)^7 - 6 * (a * f - b * c) * (a + f)^5 + 10 * (a * f - b * c)^2 * (a + f)^3 - 4 * (a * f - b * c)^3 * (a + f))` |
| `93a84f8c8412` | power=8,entry=00 | procedural | 763 → 116 | invariant_form | `construction {"entry": [0, 0], "power": 8}` | `(116 leaves; hand_derived_closed_form)` |
| `89da6e7a56f2` | power=9,entry=01 | procedural | 1531 → 67 | invariant_form | `construction {"entry": [0, 1], "power": 9}` | `(67 leaves; hand_derived_closed_form)` |
| `d2744424453b` | power=9,entry=00 | procedural | 1531 → 131 | invariant_form | `construction {"entry": [0, 0], "power": 9}` | `(131 leaves; hand_derived_closed_form)` |
| `b4f48a1745ea` | power=10,entry=01 | procedural | 3067 → 72 | invariant_form | `construction {"entry": [0, 1], "power": 10}` | `(72 leaves; hand_derived_closed_form)` |
| `f5327e634dad` | power=10,entry=00 | procedural | 3067 → 148 | invariant_form | `construction {"entry": [0, 0], "power": 10}` | `(148 leaves; hand_derived_closed_form)` |

## matrix_resolvent

Ancestry group `matrix_rational_identities`; declared kinship to existing lineages: resolvent_identity (train, generalization).

Phenomenon: The matrix resolvent identity R(z)-R(w)=(z-w)R(z)R(w) on adjugate entries.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a38c1904d599` | generic3,product_to_difference,entry=00 | procedural | 414 → 144 | closed_form_equivalent | `construction {"entry": [0, 0], "form": "product_to_difference", "matrix": "generic3"}` | `(144 leaves; hand_derived_closed_form)` |
| `bba554820eab` | symmetric3,product_to_difference,entry=00 | procedural | 416 → 146 | closed_form_equivalent | `construction {"entry": [0, 0], "form": "product_to_difference", "matrix": "symmetric3"}` | `(146 leaves; hand_derived_closed_form)` |
| `86a1b0652a0c` | generic3,product_to_difference,entry=01 | procedural | 417 → 136 | closed_form_equivalent | `construction {"entry": [0, 1], "form": "product_to_difference", "matrix": "generic3"}` | `(136 leaves; hand_derived_closed_form)` |
| `0dd9410020d3` | symmetric3,product_to_difference,entry=01 | procedural | 419 → 136 | closed_form_equivalent | `construction {"entry": [0, 1], "form": "product_to_difference", "matrix": "symmetric3"}` | `(136 leaves; hand_derived_closed_form)` |
| `1c44297c7212` | generic3,zero,entry=01 | procedural | 554 → 1 | hidden_zero | `construction {"entry": [0, 1], "form": "zero", "matrix": "generic3"}` | `0` |
| `dc417bb6975a` | symmetric3,zero,entry=01 | procedural | 556 → 1 | hidden_zero | `construction {"entry": [0, 1], "form": "zero", "matrix": "symmetric3"}` | `0` |
| `729f019ee9f3` | generic3,zero,entry=00 | procedural | 559 → 1 | hidden_zero | `construction {"entry": [0, 0], "form": "zero", "matrix": "generic3"}` | `0` |
| `f6f4b5d459d5` | symmetric3,zero,entry=00 | procedural | 563 → 1 | hidden_zero | `construction {"entry": [0, 0], "form": "zero", "matrix": "symmetric3"}` | `0` |
| `69536fee36df` | symmetric4,product_to_difference,entry=00 | procedural | 1929 → 494 | closed_form_equivalent | `construction {"entry": [0, 0], "form": "product_to_difference", "matrix": "symmetric4"}` | `(494 leaves; hand_derived_closed_form)` |
| `0bd0bbc25d62` | symmetric4,zero,entry=01 | procedural | 2414 → 1 | hidden_zero | `construction {"entry": [0, 1], "form": "zero", "matrix": "symmetric4"}` | `0` |
| `1be0adc9b311` | symmetric4,zero,entry=00 | procedural | 2424 → 1 | hidden_zero | `construction {"entry": [0, 0], "form": "zero", "matrix": "symmetric4"}` | `0` |

## matrix_tree

Ancestry group `graph_polynomials`; declared kinship to existing lineages: determinant_identities (validation, shared_theme).

Phenomenon: Weighted matrix-tree theorem: Leibniz expansion of a reduced Laplacian versus a tree sum.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `84ba90e86c5c` | graph=cycle6 | procedural | 103 → 37 | polynomial_endpoint | `construction {"edges": 6, "graph": "cycle6", "vertices": 6}` | `(37 leaves; spanning_tree_enumeration)` |
| `57fdf99061a7` | graph=wheel5 | procedural | 124 → 226 | polynomial_endpoint | `construction {"edges": 8, "graph": "wheel5", "vertices": 5}` | `(226 leaves; spanning_tree_enumeration)` |
| `c017aabdc5bb` | graph=ladder3 | procedural | 144 → 91 | polynomial_endpoint | `construction {"edges": 7, "graph": "ladder3", "vertices": 6}` | `(91 leaves; spanning_tree_enumeration)` |
| `587845211654` | graph=k5 | procedural | 191 → 626 | polynomial_endpoint | `construction {"edges": 10, "graph": "k5", "vertices": 5}` | `(626 leaves; spanning_tree_enumeration)` |
| `339052558059` | graph=k33 | procedural | 220 → 487 | polynomial_endpoint | `construction {"edges": 9, "graph": "k33", "vertices": 6}` | `(487 leaves; spanning_tree_enumeration)` |
| `cfa68eaeedd4` | graph=prism | procedural | 228 → 451 | polynomial_endpoint | `construction {"edges": 9, "graph": "prism", "vertices": 6}` | `(451 leaves; spanning_tree_enumeration)` |
| `91d9ef759dc9` | graph=wheel6 | procedural | 310 → 727 | polynomial_endpoint | `construction {"edges": 10, "graph": "wheel6", "vertices": 6}` | `(727 leaves; spanning_tree_enumeration)` |
| `4be3019fe5d0` | graph=cycle8_chord | procedural | 501 → 193 | polynomial_endpoint | `construction {"edges": 9, "graph": "cycle8_chord", "vertices": 8}` | `(193 leaves; spanning_tree_enumeration)` |
| `08fb31f63367` | graph=k34 | procedural | 854 → 3025 | polynomial_endpoint | `construction {"edges": 12, "graph": "k34", "vertices": 7}` | `(3025 leaves; spanning_tree_enumeration)` |
| `d00766a54854` | graph=k6 | procedural | 971 → 7777 | polynomial_endpoint | `construction {"edges": 15, "graph": "k6", "vertices": 6}` | `(7777 leaves; spanning_tree_enumeration)` |
| `c51048f6d785` | graph=cube | procedural | 999 → 3073 | polynomial_endpoint | `construction {"edges": 12, "graph": "cube", "vertices": 8}` | `(3073 leaves; spanning_tree_enumeration)` |

## multiple_angle_tangent

Ancestry group `linear_fractional_iteration`; declared kinship to existing lineages: continued_fraction_coordinates (test, shared_theme).

Phenomenon: Iterated doubling formula; the endpoint has degree 2^k but no nesting.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `8b3f54d365c2` | tanh,doubling=4 | procedural | 122 → 82 | closed_form_equivalent | `construction {"doublings": 4, "hyperbolic": true}` | `(82 leaves; hand_derived_closed_form)` |
| `5693ab60199a` | tan,doubling=4 | procedural | 138 → 82 | closed_form_equivalent | `construction {"doublings": 4, "hyperbolic": false}` | `(82 leaves; hand_derived_closed_form)` |
| `7b901183f570` | tan,n=5 | procedural | 159 → 27 | closed_form_equivalent | `construction {"hyperbolic": false, "n": 5}` | `(t^5 - 10 * t^3 + 5 * t) / (5 * t^4 - 10 * t^2 + 1)` |
| `888a047318a3` | tanh,n=6 | procedural | 288 → 32 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 6}` | `(6 * t^5 + 20 * t^3 + 6 * t) / (t^6 + 15 * t^4 + 15 * t^2 + 1)` |
| `9553cb7440ff` | tan,n=6 | procedural | 327 → 34 | closed_form_equivalent | `construction {"hyperbolic": false, "n": 6}` | `(6 * t^5 - 20 * t^3 + 6 * t) / (15 * t^4 - t^6 - 15 * t^2 + 1)` |
| `31e332df23e6` | tanh,n=7 | procedural | 584 → 37 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 7}` | `(t^7 + 21 * t^5 + 35 * t^3 + 7 * t) / (7 * t^6 + 35 * t^4 + 21 * t^2 + 1)` |
| `60a9ffdb01e3` | tan,n=7 | procedural | 663 → 39 | closed_form_equivalent | `construction {"hyperbolic": false, "n": 7}` | `(21 * t^5 - t^7 - 35 * t^3 + 7 * t) / (35 * t^4 - 7 * t^6 - 21 * t^2 + 1)` |
| `aa9e734421b0` | tanh,n=8 | procedural | 1176 → 42 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 8}` | `(8 * t^7 + 56 * t^5 + 56 * t^3 + 8 * t) / (t^8 + 28 * t^6 + 70 * t^4 + 28 * t^2 + 1)` |
| `db22e65376a7` | tanh,n=9 | procedural | 2360 → 47 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 9}` | `(t^9 + 36 * t^7 + 126 * t^5 + 84 * t^3 + 9 * t) / (9 * t^8 + 84 * t^6 + 126 * t^4 + 36 * t^2 + 1)` |
| `d2812c770404` | tanh,n=10 | procedural | 4728 → 52 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 10}` | `(10 * t^9 + 120 * t^7 + 252 * t^5 + 120 * t^3 + 10 * t) / (t^10 + 45 * t^8 + 210 * t^6 + 210 * t^4 + 45 * t^2 + 1)` |
| `e8f52a1719eb` | tanh,n=11 | procedural | 9464 → 57 | closed_form_equivalent | `construction {"hyperbolic": true, "n": 11}` | `(t^11 + 55 * t^9 + 330 * t^7 + 462 * t^5 + 165 * t^3 + 11 * t) / (11 * t^10 + 165 * t^8 + 462 * t^6 + 330 * t^4 + 55 * t^2 + 1)` |

## newton_halley_iteration

Ancestry group `rational_map_iteration`; declared kinship to existing lineages: nested_rational (train, shared_theme).

Phenomenon: Iterating a rational root-finding map: the tree grows geometrically but the iterate has a binomial closed form.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `4fac0d9f9e83` | newton,k=4 | procedural | 125 → 122 | closed_form_equivalent | `construction {"iterations": 4, "scheme": "newton"}` | `(122 leaves; hand_derived_closed_form)` |
| `c9bb4fbcd3c0` | newton_correction,k=3 | procedural | 192 → 58 | closed_form_equivalent | `construction {"iterations": 3, "scheme": "newton_correction"}` | `(z^8 + 28 * a * z^6 + 70 * a^2 * z^4 + 28 * a^3 * z^2 + a^4) / (8 * z^7 + 56 * a * z^5 + 56 * a^2 * z^3 + 8 * a^3 * z)` |
| `414cf88c1f32` | halley,k=3 | procedural | 234 → 210 | closed_form_equivalent | `construction {"iterations": 3, "scheme": "halley"}` | `(210 leaves; hand_derived_closed_form)` |
| `0636ac0b83db` | newton,k=5 | procedural | 263 → 250 | closed_form_equivalent | `construction {"iterations": 5, "scheme": "newton"}` | `(250 leaves; hand_derived_closed_form)` |
| `0124284c24b3` | newton,k=6 | procedural | 531 → 506 | closed_form_equivalent | `construction {"iterations": 6, "scheme": "newton"}` | `(506 leaves; hand_derived_closed_form)` |
| `3cc9d904357f` | newton_correction,k=4 | procedural | 588 → 122 | closed_form_equivalent | `construction {"iterations": 4, "scheme": "newton_correction"}` | `(122 leaves; hand_derived_closed_form)` |
| `c3c901a5043f` | halley,k=4 | procedural | 727 → 642 | closed_form_equivalent | `construction {"iterations": 4, "scheme": "halley"}` | `(642 leaves; hand_derived_closed_form)` |
| `de29180a68ef` | newton_correction,k=5 | procedural | 1776 → 250 | closed_form_equivalent | `construction {"iterations": 5, "scheme": "newton_correction"}` | `(250 leaves; hand_derived_closed_form)` |
| `1ef776805de6` | newton_correction,k=6 | procedural | 5340 → 506 | closed_form_equivalent | `construction {"iterations": 6, "scheme": "newton_correction"}` | `(506 leaves; hand_derived_closed_form)` |

## parke_taylor_relations

Ancestry group `scattering_amplitudes`; declared kinship to existing lineages: none declared.

Phenomenon: Photon decoupling: cyclic insertions of one leg into Parke-Taylor factors sum to zero.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `4e533c50db17` | u1_decoupling,n=5 | procedural | 145 → 1 | hidden_zero | `construction {"n": 5, "relation": "u1_decoupling"}` | `0` |
| `da3a1a8eb833` | kleiss_kuijf,n=5,alpha=2 | procedural | 145 → 1 | hidden_zero | `construction {"alpha": 2, "n": 5, "relation": "kleiss_kuijf"}` | `0` |
| `d39622010f23` | kleiss_kuijf,n=5,alpha=1 | procedural | 148 → 1 | hidden_zero | `construction {"alpha": 1, "n": 5, "relation": "kleiss_kuijf"}` | `0` |
| `1b27a253d87e` | kleiss_kuijf,n=6,alpha=3 | procedural | 216 → 1 | hidden_zero | `construction {"alpha": 3, "n": 6, "relation": "kleiss_kuijf"}` | `0` |
| `d7f9949e3629` | u1_decoupling,n=6 | procedural | 216 → 1 | hidden_zero | `construction {"n": 6, "relation": "u1_decoupling"}` | `0` |
| `e06da3041927` | kleiss_kuijf,n=6,alpha=1 | procedural | 216 → 1 | hidden_zero | `construction {"alpha": 1, "n": 6, "relation": "kleiss_kuijf"}` | `0` |
| `025b3a29873a` | kleiss_kuijf,n=7,alpha=4 | procedural | 301 → 1 | hidden_zero | `construction {"alpha": 4, "n": 7, "relation": "kleiss_kuijf"}` | `0` |
| `abba5c24d17d` | kleiss_kuijf,n=6,alpha=2 | procedural | 308 → 1 | hidden_zero | `construction {"alpha": 2, "n": 6, "relation": "kleiss_kuijf"}` | `0` |
| `2b15e714f996` | u1_decoupling,n=9 | procedural | 513 → 1 | hidden_zero | `construction {"n": 9, "relation": "u1_decoupling"}` | `0` |
| `9e63c7536fb4` | kleiss_kuijf,n=7,alpha=3 | procedural | 561 → 1 | hidden_zero | `construction {"alpha": 3, "n": 7, "relation": "kleiss_kuijf"}` | `0` |
| `c9ec193f5328` | kleiss_kuijf,n=8,alpha=4 | procedural | 928 → 1 | hidden_zero | `construction {"alpha": 4, "n": 8, "relation": "kleiss_kuijf"}` | `0` |

## pfaff_saalschutz

Ancestry group `hypergeometric_summation`; declared kinship to existing lineages: none declared.

Phenomenon: A balanced terminating 3F2 equals a product of four Pochhammer symbols.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `bf3d7ace8d59` | n=3 | procedural | 109 → 80 | closed_form_equivalent | `construction {"n": 3}` | `(80 leaves; hand_derived_closed_form)` |
| `f66f8e80a95a` | n=4 | procedural | 184 → 108 | closed_form_equivalent | `construction {"n": 4}` | `(108 leaves; hand_derived_closed_form)` |
| `a84657f03357` | n=5 | procedural | 281 → 136 | closed_form_equivalent | `construction {"n": 5}` | `(136 leaves; hand_derived_closed_form)` |
| `f23871ff82c8` | n=6 | procedural | 396 → 164 | closed_form_equivalent | `construction {"n": 6}` | `(164 leaves; hand_derived_closed_form)` |
| `5a6d7ba59430` | n=7 | procedural | 533 → 192 | closed_form_equivalent | `construction {"n": 7}` | `(192 leaves; hand_derived_closed_form)` |
| `6533184e8770` | n=8 | procedural | 688 → 220 | closed_form_equivalent | `construction {"n": 8}` | `(220 leaves; hand_derived_closed_form)` |
| `2ba8c53d4b38` | n=9 | procedural | 865 → 248 | closed_form_equivalent | `construction {"n": 9}` | `(248 leaves; hand_derived_closed_form)` |
| `442b95624a4d` | n=11 | procedural | 1277 → 304 | closed_form_equivalent | `construction {"n": 11}` | `(304 leaves; hand_derived_closed_form)` |
| `f5d42406bfb2` | n=13 | procedural | 1769 → 360 | closed_form_equivalent | `construction {"n": 13}` | `(360 leaves; hand_derived_closed_form)` |
| `05fca5663f16` | n=15 | procedural | 2341 → 416 | closed_form_equivalent | `construction {"n": 15}` | `(416 leaves; hand_derived_closed_form)` |
| `f7f6f3203be9` | n=17 | procedural | 2993 → 472 | closed_form_equivalent | `construction {"n": 17}` | `(472 leaves; hand_derived_closed_form)` |

## pfaffian_determinant

Ancestry group `determinant_algorithms`; declared kinship to existing lineages: determinant_identities (validation, shared_theme).

Phenomenon: Pfaffian expansion of a block skew matrix equals a signed determinant of the block.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `8d16c4a25bb7` | block,k=2 | procedural | 8 → 10 | polynomial_endpoint | `b12 * b21 - b11 * b22` | `-(b11 * b22 - b12 * b21)` |
| `b464e1b70540` | literal-4 | literal | 13 → 40 | expanded_required_form_larger | `(a12*a34-a13*a24+a14*a23)^2` | `a12^2*a34^2+a13^2*a24^2+a14^2*a23^2-2*a12*a13*a24*a34+2*a12*a14*a23*a34-2*a13*a14*a23*a24` |
| `52c40f09cde3` | generic,n=4 | procedural | 40 → 13 | closed_form_equivalent | `a12^2 * a34^2 - 2 * a12 * a13 * a24 * a34 + 2 * a12 * a14 * a23 * a34 + a13^2 * a24^2 - 2 * a13 * a14 * a23 * a24 + a14^2 * a23^2` | `(a12 * a34 - a13 * a24 + a14 * a23)^2` |
| `7e817401801b` | block,k=4 | procedural | 139 → 133 | polynomial_endpoint | `construction {"k": 4, "kind": "block_skew"}` | `(133 leaves; leibniz_expansion)` |
| `5df6066db6d2` | structured,n=4,numeric | procedural | 199 → 45 | closed_form_equivalent | `construction {"kind": "structured_skew", "n": 4, "numeric": true}` | `(2 * (x1 - x2) * (6 * x3 - 6 * x4) - 3 * (x1 - x3) * (5 * x2 - 5 * x4) + 4 * (x1 - x4) * (4 * x2 - 4 * x3))^2` |
| `4d77124b14a9` | structured,n=4 | procedural | 298 → 55 | closed_form_equivalent | `construction {"kind": "structured_skew", "n": 4, "numeric": false}` | `(55 leaves; hand_derived_closed_form)` |
| `35fd0eb236de` | generic,n=6 | procedural | 1036 → 70 | closed_form_equivalent | `construction {"kind": "generic_skew", "n": 6}` | `(70 leaves; hand_derived_closed_form)` |
| `ca097f3f48f9` | structured,n=6,numeric | procedural | 8481 → 253 | closed_form_equivalent | `construction {"kind": "structured_skew", "n": 6, "numeric": true}` | `(253 leaves; hand_derived_closed_form)` |

## plucker_relations

Ancestry group `determinant_algorithms`; declared kinship to existing lineages: determinant_identities (validation, shared_theme).

Phenomenon: A Grassmann-Plucker relation among expanded maximal minors is identically zero.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `51c5c04dca6c` | k=3,n=5,I=(0, 1),J=(2, 3, 4, 0) | procedural | 173 → 1 | hidden_zero | `construction {"I": [0, 1], "J": [2, 3, 4, 0], "k": 3, "n": 5}` | `0` |
| `09cb1532b3bb` | k=3,n=6,I=(0, 3),J=(1, 2, 4, 5) | procedural | 231 → 1 | hidden_zero | `construction {"I": [0, 3], "J": [1, 2, 4, 5], "k": 3, "n": 6}` | `0` |
| `281e0dc34ce9` | k=3,n=6,I=(4, 5),J=(0, 1, 2, 3) | procedural | 231 → 1 | hidden_zero | `construction {"I": [4, 5], "J": [0, 1, 2, 3], "k": 3, "n": 6}` | `0` |
| `2e8dafc9b770` | k=3,n=7,I=(2, 5),J=(0, 1, 3, 6) | procedural | 231 → 1 | hidden_zero | `construction {"I": [2, 5], "J": [0, 1, 3, 6], "k": 3, "n": 7}` | `0` |
| `c351896dde80` | k=3,n=6,I=(0, 1),J=(2, 3, 4, 5) | procedural | 231 → 1 | hidden_zero | `construction {"I": [0, 1], "J": [2, 3, 4, 5], "k": 3, "n": 6}` | `0` |
| `b4fb172db7ca` | k=4,n=6,I=(0, 1, 2),J=(3, 4, 5, 0, 1) | procedural | 803 → 1 | hidden_zero | `construction {"I": [0, 1, 2], "J": [3, 4, 5, 0, 1], "k": 4, "n": 6}` | `0` |
| `461e22967059` | k=4,n=7,I=(0, 1, 2),J=(3, 4, 5, 6, 0) | procedural | 1071 → 1 | hidden_zero | `construction {"I": [0, 1, 2], "J": [3, 4, 5, 6, 0], "k": 4, "n": 7}` | `0` |
| `1cead55d753b` | k=4,n=8,I=(0, 2, 4),J=(1, 3, 5, 6, 7) | procedural | 1338 → 1 | hidden_zero | `construction {"I": [0, 2, 4], "J": [1, 3, 5, 6, 7], "k": 4, "n": 8}` | `0` |
| `5c0cb353466d` | k=4,n=8,I=(0, 1, 2),J=(3, 4, 5, 6, 7) | procedural | 1338 → 1 | hidden_zero | `construction {"I": [0, 1, 2], "J": [3, 4, 5, 6, 7], "k": 4, "n": 8}` | `0` |

## poisson_brackets

Ancestry group `differential_invariants`; declared kinship to existing lineages: rational_differentiation (train, shared_theme).

Phenomenon: Canonical brackets with two degrees of freedom: Jacobi and Leibniz identities vanish.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a95c8421df2f` | two_dof,leibniz | procedural | 194 → 1 | hidden_zero | `construction {"functions": "two_dof", "identity": "leibniz"}; ops ['canonical_poisson_brackets_two_degrees']` | `0` |
| `02ffe92d25dc` | canonical_b,leibniz | procedural | 204 → 1 | hidden_zero | `construction {"functions": "canonical_b", "identity": "leibniz"}; ops ['canonical_poisson_brackets']` | `0` |
| `c32c81e4abe2` | canonical_a,leibniz | procedural | 250 → 1 | hidden_zero | `construction {"functions": "canonical_a", "identity": "leibniz"}; ops ['canonical_poisson_brackets']` | `0` |
| `e14e3946844e` | so3,casimir | procedural | 250 → 1 | hidden_zero | `construction {"functions": "so3", "identity": "casimir"}; ops ['lie_poisson_so3_brackets']` | `0` |
| `1c0a3cde9ed3` | so3,leibniz | procedural | 363 → 1 | hidden_zero | `construction {"functions": "so3", "identity": "leibniz"}; ops ['lie_poisson_so3_brackets']` | `0` |
| `db171f5424ee` | two_dof,jacobi | procedural | 384 → 1 | hidden_zero | `construction {"functions": "two_dof", "identity": "jacobi"}; ops ['canonical_poisson_brackets_two_degrees']` | `0` |
| `f30dafd13bf9` | canonical_b,jacobi | procedural | 434 → 1 | hidden_zero | `construction {"functions": "canonical_b", "identity": "jacobi"}; ops ['canonical_poisson_brackets']` | `0` |
| `1ace84778e6c` | canonical_c,leibniz | procedural | 447 → 1 | hidden_zero | `construction {"functions": "canonical_c", "identity": "leibniz"}; ops ['canonical_poisson_brackets']` | `0` |
| `a23755e60ec6` | canonical_a,jacobi | procedural | 607 → 1 | hidden_zero | `construction {"functions": "canonical_a", "identity": "jacobi"}; ops ['canonical_poisson_brackets']` | `0` |
| `7eea8a09ec42` | so3,jacobi | procedural | 1274 → 1 | hidden_zero | `construction {"functions": "so3", "identity": "jacobi"}; ops ['lie_poisson_so3_brackets']` | `0` |
| `af7fd84f7a85` | canonical_c,jacobi | procedural | 1681 → 1 | hidden_zero | `construction {"functions": "canonical_c", "identity": "jacobi"}; ops ['canonical_poisson_brackets']` | `0` |

## polynomial_composition

Ancestry group `polynomial_composition`; declared kinship to existing lineages: polynomial_representations (validation, shared_theme).

Phenomenon: Composition T2(T2(x)) = T4(x).

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `d040d4dd3bcf` | literal-t2t2 | literal | 13 → 12 | expanded_required_form_larger | `2*(2*x^2-1)^2-1` | `8*x^4-8*x^2+1` |
| `2331ab12c622` | chebyshev,m=2,n=4 | procedural | 18 → 22 | expanded_required_form_larger | `2 * (8 * x^4 - 8 * x^2 + 1)^2 - 1` | `128 * x^8 - 256 * x^6 + 160 * x^4 - 32 * x^2 + 1` |
| `0edb3285e923` | dickson,m=3,n=2 | procedural | 22 → 23 | expanded_required_form_larger | `(x^2 - 2 * a)^3 - 3 * a^2 * (x^2 - 2 * a)` | `x^6 - 6 * a * x^4 + 9 * a^2 * x^2 - 2 * a^3` |
| `c03aec5e4edd` | dickson,m=3,n=3 | procedural | 24 → 32 | expanded_required_form_larger | `(x^3 - 3 * a * x)^3 - 3 * a^3 * (x^3 - 3 * a * x)` | `x^9 - 9 * a * x^7 + 27 * a^2 * x^5 - 30 * a^3 * x^3 + 9 * a^4 * x` |
| `226d6726e083` | dickson,m=4,n=2 | procedural | 29 → 31 | expanded_required_form_larger | `2 * a^4 - 4 * a^2 * (x^2 - 2 * a)^2 + (x^2 - 2 * a)^4` | `x^8 - 8 * a * x^6 + 20 * a^2 * x^4 - 16 * a^3 * x^2 + 2 * a^4` |
| `976ae4f3a1f4` | dickson,m=3,n=4 | procedural | 38 → 47 | expanded_required_form_larger | `(x^4 - 4 * a * x^2 + 2 * a^2)^3 - 3 * a^4 * (x^4 - 4 * a * x^2 + 2 * a^2)` | `x^12 - 12 * a * x^10 + 54 * a^2 * x^8 - 112 * a^3 * x^6 + 105 * a^4 * x^4 - 36 * a^5 * x^2 + 2 * a^6` |
| `96a72af2df1b` | chebyshev,m=5,n=5 | procedural | 50 → 64 | expanded_required_form_larger | `80 * x^5 + 16 * (16 * x^5 - 20 * x^3 + 5 * x)^5 - 100 * x^3 - 20 * (16 * x^5 - 20 * x^3 + 5 * x)^3 + 25 * x` | `(64 leaves; explicit_chebyshev_coefficients)` |
| `4d19e461a7d5` | dickson,m=5,n=5 | procedural | 63 → 96 | expanded_required_form_larger | `construction {"inner": 5, "kind": "dickson", "outer": 5}` | `(96 leaves; explicit_dickson_coefficients)` |

## q_binomial

Ancestry group `q_series`; declared kinship to existing lineages: none declared.

Phenomenon: A sum of Gaussian-binomial quotients factors into a q-shifted product.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `2479bae8e4b6` | theorem,n=5 | procedural | 118 → 30 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 5}` | `(q^4 * z + 1) * (q^3 * z + 1) * (q^2 * z + 1) * (q * z + 1) * (z + 1)` |
| `0587ed865f29` | pascal,n=11,k=5 | procedural | 146 → 79 | closed_form_equivalent | `construction {"identity": "q_pascal", "k": 5, "n": 11}` | `(1 - q^11) * (1 - q^10) * (1 - q^9) * (1 - q^8) * (1 - q^7) / ((1 - q^5) * (1 - q^4) * (1 - q^3) * (1 - q^2) * (1 - q))` |
| `3488d48eeff4` | theorem,n=6 | procedural | 171 → 37 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 6}` | `(q^5 * z + 1) * (q^4 * z + 1) * (q^3 * z + 1) * (q^2 * z + 1) * (q * z + 1) * (z + 1)` |
| `8863fad5d182` | pascal,n=14,k=7 | procedural | 194 → 111 | closed_form_equivalent | `construction {"identity": "q_pascal", "k": 7, "n": 14}` | `(111 leaves; hand_derived_closed_form)` |
| `fda8203a11f9` | theorem,n=7 | procedural | 224 → 44 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 7}` | `(q^6 * z + 1) * (q^5 * z + 1) * (q^4 * z + 1) * (q^3 * z + 1) * (q^2 * z + 1) * (q * z + 1) * (z + 1)` |
| `0553308e3d34` | theorem,n=8 | procedural | 293 → 51 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 8}` | `(q^7 * z + 1) * (q^6 * z + 1) * (q^5 * z + 1) * (q^4 * z + 1) * (q^3 * z + 1) * (q^2 * z + 1) * (q * z + 1) * (z + 1)` |
| `6fd7facbc2b2` | theorem,n=9 | procedural | 362 → 58 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 9}` | `(q^8 * z + 1) * (q^7 * z + 1) * (q^6 * z + 1) * (q^5 * z + 1) * (q^4 * z + 1) * (q^3 * z + 1) * (q^2 * z + 1) * (q * z + 1) * (z + 1)` |
| `6206aca57823` | theorem,n=11 | procedural | 532 → 72 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 11}` | `(72 leaves; hand_derived_closed_form)` |
| `2c9ca2cb5f2c` | theorem,n=12 | procedural | 633 → 79 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 12}` | `(79 leaves; hand_derived_closed_form)` |
| `4de49304f6d4` | theorem,n=13 | procedural | 734 → 86 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 13}` | `(86 leaves; hand_derived_closed_form)` |
| `0c6692574b8e` | theorem,n=15 | procedural | 968 → 100 | closed_form_equivalent | `construction {"identity": "q_binomial_theorem", "n": 15}` | `(100 leaves; hand_derived_closed_form)` |

## q_vandermonde

Ancestry group `q_series`; declared kinship to existing lineages: none declared.

Phenomenon: q-Chu-Vandermonde: products of Gaussian quotients sum to a single quotient.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `2dd16cf5a3a0` | m=5,n=3,r=4 | procedural | 116 → 63 | closed_form_equivalent | `construction {"m": 5, "n": 3, "r": 4}` | `(1 - q^8) * (1 - q^7) * (1 - q^6) * (1 - q^5) / ((1 - q^4) * (1 - q^3) * (1 - q^2) * (1 - q))` |
| `dbe81a904f67` | m=5,n=5,r=5 | procedural | 119 → 79 | closed_form_equivalent | `construction {"m": 5, "n": 5, "r": 5}` | `(1 - q^10) * (1 - q^9) * (1 - q^8) * (1 - q^7) * (1 - q^6) / ((1 - q^5) * (1 - q^4) * (1 - q^3) * (1 - q^2) * (1 - q))` |
| `e69dbbb6b4e2` | m=6,n=4,r=5 | procedural | 159 → 79 | closed_form_equivalent | `construction {"m": 6, "n": 4, "r": 5}` | `(1 - q^10) * (1 - q^9) * (1 - q^8) * (1 - q^7) * (1 - q^6) / ((1 - q^5) * (1 - q^4) * (1 - q^3) * (1 - q^2) * (1 - q))` |
| `f04e7998d34d` | m=6,n=6,r=6 | procedural | 175 → 95 | closed_form_equivalent | `construction {"m": 6, "n": 6, "r": 6}` | `(95 leaves; hand_derived_closed_form)` |
| `0705489867ae` | m=7,n=5,r=6 | procedural | 234 → 95 | closed_form_equivalent | `construction {"m": 7, "n": 5, "r": 6}` | `(95 leaves; hand_derived_closed_form)` |
| `984526d12953` | m=8,n=6,r=7 | procedural | 295 → 111 | closed_form_equivalent | `construction {"m": 8, "n": 6, "r": 7}` | `(111 leaves; hand_derived_closed_form)` |
| `80412dac4b7f` | m=9,n=7,r=8 | procedural | 388 → 127 | closed_form_equivalent | `construction {"m": 9, "n": 7, "r": 8}` | `(127 leaves; hand_derived_closed_form)` |
| `37cd30c63644` | m=10,n=8,r=9 | procedural | 467 → 143 | closed_form_equivalent | `construction {"m": 10, "n": 8, "r": 9}` | `(143 leaves; hand_derived_closed_form)` |
| `ec34f2dfaf66` | m=12,n=9,r=10 | procedural | 657 → 159 | closed_form_equivalent | `construction {"m": 12, "n": 9, "r": 10}` | `(159 leaves; hand_derived_closed_form)` |

## queue_occupancy

Ancestry group `birth_death_queues`; declared kinship to existing lineages: authored:c03 (authored_v4, shared_theme).

Phenomenon: Mean occupancy of an M/M/1/2 queue.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `b5baa233718b` | literal-k2 | literal | 22 → 24 | partial_fraction_form | `(0+1*p+2*p^2)*(1-p)/(1-p^3)` | `p/(1-p)-3*p^3/(1-p^3)` |
| `06b27ad51297` | erlang_b,c=4 | procedural | 100 → 33 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 4}` | `a^4 / (24 * (a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `9388dd16e074` | erlang_b,c=5 | procedural | 204 → 40 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 5}` | `a^5 / (120 * (a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `2eed8e40ddfa` | erlang_b,c=6 | procedural | 412 → 47 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 6}` | `a^6 / (720 * (a^6 / 720 + a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `e62f1a87fe43` | erlang_b,c=7 | procedural | 828 → 54 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 7}` | `a^7 / (5040 * (a^7 / 5040 + a^6 / 720 + a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `aad4f86ddc07` | erlang_b,c=8 | procedural | 1660 → 61 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 8}` | `a^8 / (40320 * (a^8 / 40320 + a^7 / 5040 + a^6 / 720 + a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `c4a0646a6d2e` | erlang_b,c=9 | procedural | 3324 → 68 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 9}` | `a^9 / (362880 * (a^9 / 362880 + a^8 / 40320 + a^7 / 5040 + a^6 / 720 + a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |
| `169577a979ea` | erlang_b,c=10 | procedural | 6652 → 75 | closed_form_equivalent | `construction {"quantity": "erlang_b", "servers": 10}` | `a^10 / (3628800 * (a^10 / 3628800 + a^9 / 362880 + a^8 / 40320 + a^7 / 5040 + a^6 / 720 + a^5 / 120 + a^4 / 24 + a^3 / 6 + a^2 / 2 + a + 1))` |

## rank2_cluster_mutation

Ancestry group `laurent_phenomenon`; declared kinship to existing lineages: none declared.

Phenomenon: Nested exchange relations; the Laurent phenomenon makes every denominator a monomial.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `27b0ba9fc845` | b=2,c=1,step=5,coefficient | procedural | 28 → 21 | laurent_normal_form | `x * (q + (q + (y^2 + q) / x)^2 / y^2) / (y^2 + q)` | `(q * x^2 + 2 * q * x + y^2 + q) / (x * y^2)` |
| `86b3124d6263` | b=1,c=2,step=8 | procedural | 126 → 1 | laurent_normal_form | `construction {"coefficient": false, "exponents": [1, 2], "step": 8}` | `y` |
| `ccc1489e3eb5` | b=1,c=3,step=8 | procedural | 126 → 9 | laurent_normal_form | `construction {"coefficient": false, "exponents": [1, 3], "step": 8}` | `(x^3 + 1) / y` |
| `e5595bccdaa1` | b=1,c=3,step=8,coefficient | procedural | 126 → 14707 | laurent_normal_form | `construction {"coefficient": true, "exponents": [1, 3], "step": 8}` | `(14707 leaves; kernel_cancel_normal_form)` |
| `0de5fcf3c3cc` | b=2,c=1,step=8 | procedural | 130 → 1 | laurent_normal_form | `construction {"coefficient": false, "exponents": [2, 1], "step": 8}` | `y` |
| `1e04bc5e52cc` | b=1,c=3,step=9 | procedural | 201 → 1 | laurent_normal_form | `construction {"coefficient": false, "exponents": [1, 3], "step": 9}` | `x` |
| `e5530ec8c0b1` | b=1,c=3,step=9,coefficient | procedural | 201 → 17762 | laurent_normal_form | `construction {"coefficient": true, "exponents": [1, 3], "step": 9}` | `(17762 leaves; kernel_cancel_normal_form)` |
| `70e293dfa06a` | b=1,c=3,step=10 | procedural | 335 → 1 | laurent_normal_form | `construction {"coefficient": false, "exponents": [1, 3], "step": 10}` | `y` |

## rational_bezier

Ancestry group `computer_aided_geometry`; declared kinship to existing lineages: none declared.

Phenomenon: Projected rational de Casteljau nests quotients; the Bernstein form has one denominator.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `4656a7b097e5` | degree=3,weights=integer | procedural | 120 → 74 | closed_form_equivalent | `construction {"degree": 3, "weights": "integer"}` | `(74 leaves; hand_derived_closed_form)` |
| `512c8f95610e` | degree=3,weights=symbolic | procedural | 153 → 81 | closed_form_equivalent | `construction {"degree": 3, "weights": "symbolic"}` | `(81 leaves; hand_derived_closed_form)` |
| `40f093dfaf5b` | degree=4,weights=integer | procedural | 256 → 99 | closed_form_equivalent | `construction {"degree": 4, "weights": "integer"}` | `(99 leaves; hand_derived_closed_form)` |
| `fe4fea32468a` | degree=4,weights=symbolic | procedural | 321 → 108 | closed_form_equivalent | `construction {"degree": 4, "weights": "symbolic"}` | `(108 leaves; hand_derived_closed_form)` |
| `7fa145e7dea8` | degree=5,weights=integer | procedural | 528 → 124 | closed_form_equivalent | `construction {"degree": 5, "weights": "integer"}` | `(124 leaves; hand_derived_closed_form)` |
| `3ea7c1b6df6d` | degree=5,weights=symbolic | procedural | 657 → 135 | closed_form_equivalent | `construction {"degree": 5, "weights": "symbolic"}` | `(135 leaves; hand_derived_closed_form)` |
| `420ca33c7bd8` | degree=6,weights=integer | procedural | 1072 → 149 | closed_form_equivalent | `construction {"degree": 6, "weights": "integer"}` | `(149 leaves; hand_derived_closed_form)` |
| `b5772a49ce20` | degree=7,weights=integer | procedural | 2160 → 174 | closed_form_equivalent | `construction {"degree": 7, "weights": "integer"}` | `(174 leaves; hand_derived_closed_form)` |
| `d0e8c789749f` | degree=7,weights=symbolic | procedural | 2673 → 189 | closed_form_equivalent | `construction {"degree": 7, "weights": "symbolic"}` | `(189 leaves; hand_derived_closed_form)` |
| `e2384110e3cf` | degree=8,weights=integer | procedural | 4336 → 199 | closed_form_equivalent | `construction {"degree": 8, "weights": "integer"}` | `(199 leaves; hand_derived_closed_form)` |
| `84264fa2dcc8` | degree=9,weights=integer | procedural | 8688 → 224 | closed_form_equivalent | `construction {"degree": 9, "weights": "integer"}` | `(224 leaves; hand_derived_closed_form)` |

## reciprocal_symmetric

Ancestry group `symmetric_functions`; declared kinship to existing lineages: reciprocal_relation (train, generalization), authored:d03 (authored_v4, shared_theme).

Phenomenon: Reciprocal sums and elementary symmetric quotients: the shorter side depends on direction and goal.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `ddb298e4d7e6` | pairs,n=6 | procedural | 106 → 95 | common_denominator_form | `construction {"kind": "pairs", "n": 6}` | `(95 leaves; hand_derived_closed_form)` |
| `e4f01e841379` | reciprocals_reverse,n=9 | procedural | 110 → 28 | closed_form_equivalent | `construction {"kind": "reciprocals_reverse", "n": 9}` | `1 / x1 + 1 / x2 + 1 / x3 + 1 / x4 + 1 / x5 + 1 / x6 + 1 / x7 + 1 / x8 + 1 / x9` |
| `892b3355bfea` | pairs,n=7 | procedural | 148 → 149 | common_denominator_form | `construction {"kind": "pairs", "n": 7}` | `(149 leaves; hand_derived_closed_form)` |
| `b5641a658704` | pairs_reverse,n=7 | procedural | 149 → 148 | closed_form_equivalent | `construction {"kind": "pairs_reverse", "n": 7}` | `(148 leaves; hand_derived_closed_form)` |
| `f579840f4493` | reciprocals_reverse,n=11 | procedural | 156 → 34 | closed_form_equivalent | `construction {"kind": "reciprocals_reverse", "n": 11}` | `1 / x1 + 1 / x10 + 1 / x11 + 1 / x2 + 1 / x3 + 1 / x4 + 1 / x5 + 1 / x6 + 1 / x7 + 1 / x8 + 1 / x9` |
| `55f01a01b046` | reciprocals_reverse,n=12 | procedural | 182 → 37 | closed_form_equivalent | `construction {"kind": "reciprocals_reverse", "n": 12}` | `1 / x1 + 1 / x10 + 1 / x11 + 1 / x12 + 1 / x2 + 1 / x3 + 1 / x4 + 1 / x5 + 1 / x6 + 1 / x7 + 1 / x8 + 1 / x9` |
| `64f2a735692d` | pairs_reverse,n=8 | procedural | 222 → 197 | closed_form_equivalent | `construction {"kind": "pairs_reverse", "n": 8}` | `(197 leaves; hand_derived_closed_form)` |
| `b41d1b39d0ea` | pairs,n=9 | procedural | 253 → 317 | common_denominator_form | `construction {"kind": "pairs", "n": 9}` | `(317 leaves; hand_derived_closed_form)` |
| `3deb4534d4b9` | pairs_reverse,n=9 | procedural | 317 → 253 | closed_form_equivalent | `construction {"kind": "pairs_reverse", "n": 9}` | `(253 leaves; hand_derived_closed_form)` |
| `4ecc0e3e4fd2` | pairs_reverse,n=10 | procedural | 437 → 316 | closed_form_equivalent | `construction {"kind": "pairs_reverse", "n": 10}` | `(316 leaves; hand_derived_closed_form)` |
| `f3224075f773` | pairs_reverse,n=11 | procedural | 585 → 386 | closed_form_equivalent | `construction {"kind": "pairs_reverse", "n": 11}` | `(386 leaves; hand_derived_closed_form)` |

## resultant_product

Ancestry group `elimination_theory`; declared kinship to existing lineages: vandermonde_determinant (validation, shared_theme).

Phenomenon: Resultant of a quadratic and a linear factor written in coefficients.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `6b6586b1a192` | literal-21 | literal | 13 → 11 | factored_quotient_form | `(r1*r2)-(r1+r2)*s1+s1^2` | `(r1-s1)*(r2-s1)` |
| `566d28904e78` | degrees=1,3 | procedural | 30 → 16 | factored_quotient_form | `r1^3 - r1^2 * (s1 + s2 + s3) - s1 * s2 * s3 + r1 * (s1 * s2 + s1 * s3 + s2 * s3)` | `(r1 - s1) * (r1 - s2) * (r1 - s3)` |
| `535812b39406` | degrees=3,3,numeric_roots | procedural | 135 → 35 | factored_quotient_form | `construction {"degrees": [3, 3], "numeric_roots": true}` | `-s1 * s2 * s3 * (1 - s1) * (2 - s1) * (1 - s2) * (2 - s2) * (1 - s3) * (2 - s3)` |
| `acde3d444ab6` | degrees=2,3 | procedural | 180 → 31 | factored_quotient_form | `construction {"degrees": [2, 3], "numeric_roots": false}` | `(r1 - s1) * (r1 - s2) * (r1 - s3) * (r2 - s1) * (r2 - s2) * (r2 - s3)` |
| `ad746266eb0a` | degrees=3,4,numeric_roots | procedural | 341 → 45 | factored_quotient_form | `construction {"degrees": [3, 4], "numeric_roots": true}` | `s1 * s2 * s3 * s4 * (1 - s1) * (2 - s1) * (1 - s2) * (2 - s2) * (1 - s3) * (2 - s3) * (1 - s4) * (2 - s4)` |
| `15aee1c367a4` | degrees=2,4 | procedural | 500 → 41 | factored_quotient_form | `construction {"degrees": [2, 4], "numeric_roots": false}` | `(r1 - s1) * (r1 - s2) * (r1 - s3) * (r1 - s4) * (r2 - s1) * (r2 - s2) * (r2 - s3) * (r2 - s4)` |
| `74a76aac1ffe` | degrees=3,3 | procedural | 756 → 46 | factored_quotient_form | `construction {"degrees": [3, 3], "numeric_roots": false}` | `(r1 - s1) * (r1 - s2) * (r1 - s3) * (r2 - s1) * (r2 - s2) * (r2 - s3) * (r3 - s1) * (r3 - s2) * (r3 - s3)` |
| `475c0b21488a` | degrees=3,4 | procedural | 2666 → 61 | factored_quotient_form | `construction {"degrees": [3, 4], "numeric_roots": false}` | `(61 leaves; hand_derived_closed_form)` |

## rotation_composition

Ancestry group `matrix_rational_identities`; declared kinship to existing lineages: none declared.

Phenomenon: A product of rotation matrices equals one rotation with a composed Gibbs vector.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a411f701f448` | rotations=2,entry=12 | procedural | 144 → 159 | composed_parameter_form | `construction {"entry": [1, 2], "rotations": 2}` | `(159 leaves; hand_derived_composed_gibbs_vector)` |
| `a67a76ab8eb1` | rotations=2,entry=00 | procedural | 144 → 183 | composed_parameter_form | `construction {"entry": [0, 0], "rotations": 2}` | `(183 leaves; hand_derived_composed_gibbs_vector)` |
| `c4c64f25aa24` | rotations=2,entry=01 | procedural | 144 → 159 | composed_parameter_form | `construction {"entry": [0, 1], "rotations": 2}` | `(159 leaves; hand_derived_composed_gibbs_vector)` |
| `d113be2cee43` | rotations=2,entry=22 | procedural | 144 → 183 | composed_parameter_form | `construction {"entry": [2, 2], "rotations": 2}` | `(183 leaves; hand_derived_composed_gibbs_vector)` |
| `3858242a5b4d` | rotations=3,entry=00 | procedural | 506 → 1089 | composed_parameter_form | `construction {"entry": [0, 0], "rotations": 3}` | `(1089 leaves; hand_derived_composed_gibbs_vector)` |
| `971f6e0da397` | rotations=3,entry=01 | procedural | 506 → 990 | composed_parameter_form | `construction {"entry": [0, 1], "rotations": 3}` | `(990 leaves; hand_derived_composed_gibbs_vector)` |
| `f0454e04d598` | rotations=3,entry=12 | procedural | 506 → 990 | composed_parameter_form | `construction {"entry": [1, 2], "rotations": 3}` | `(990 leaves; hand_derived_composed_gibbs_vector)` |
| `5c7ed2a80dd5` | rotations=4,entry=00 | procedural | 1592 → 6525 | composed_parameter_form | `construction {"entry": [0, 0], "rotations": 4}` | `(6525 leaves; hand_derived_composed_gibbs_vector)` |
| `5cbaf97462b9` | rotations=4,entry=01 | procedural | 1592 → 5973 | composed_parameter_form | `construction {"entry": [0, 1], "rotations": 4}` | `(5973 leaves; hand_derived_composed_gibbs_vector)` |
| `8b7bb17f44ff` | rotations=4,entry=12 | procedural | 1592 → 5973 | composed_parameter_form | `construction {"entry": [1, 2], "rotations": 4}` | `(5973 leaves; hand_derived_composed_gibbs_vector)` |

## schur_bialternant

Ancestry group `symmetric_functions`; declared kinship to existing lineages: vandermonde_determinant (validation, special_case).

Phenomenon: A ratio of alternants equals a tableau sum; the Vandermonde divides exactly.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `6e0e4a59e72b` | n=4,shape=(2, 1) | procedural | 413 → 81 | polynomial_endpoint | `construction {"n": 4, "shape": [2, 1]}` | `(81 leaves; semistandard_tableaux_enumeration)` |
| `af0426342f89` | n=4,shape=(1,) | procedural | 413 → 5 | polynomial_endpoint | `construction {"n": 4, "shape": [1]}` | `x1 + x2 + x3 + x4` |
| `0cdcd5d49c0d` | n=4,shape=(2, 1, 1) | procedural | 461 → 79 | polynomial_endpoint | `construction {"n": 4, "shape": [2, 1, 1]}` | `(79 leaves; semistandard_tableaux_enumeration)` |
| `8477e8dba9ad` | n=4,shape=(3, 2, 1) | procedural | 461 → 329 | polynomial_endpoint | `construction {"n": 4, "shape": [3, 2, 1]}` | `(329 leaves; semistandard_tableaux_enumeration)` |
| `5d06ba4d5953` | n=4,shape=(2, 2, 1, 1) | procedural | 485 → 55 | polynomial_endpoint | `construction {"n": 4, "shape": [2, 2, 1, 1]}` | `(55 leaves; semistandard_tableaux_enumeration)` |
| `28e6a7adc23a` | n=5,shape=(2, 1) | procedural | 2765 → 151 | polynomial_endpoint | `construction {"n": 5, "shape": [2, 1]}` | `(151 leaves; semistandard_tableaux_enumeration)` |
| `a29697d852c6` | n=5,shape=(1, 1) | procedural | 2765 → 31 | polynomial_endpoint | `construction {"n": 5, "shape": [1, 1]}` | `x1 * x2 + x1 * x3 + x1 * x4 + x1 * x5 + x2 * x3 + x2 * x4 + x2 * x5 + x3 * x4 + x3 * x5 + x4 * x5` |
| `ad4cb85b2963` | n=5,shape=(1,) | procedural | 2765 → 6 | polynomial_endpoint | `construction {"n": 5, "shape": [1]}` | `x1 + x2 + x3 + x4 + x5` |

## schur_pfaffian

Ancestry group `determinant_algorithms`; declared kinship to existing lineages: determinant_identities (validation, shared_theme).

Phenomenon: A Pfaffian of rational entries factors into a product; matchings cancel pairwise.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `0b0b6649a42f` | shifted,n=2 | procedural | 9 → 9 | identity_control | `-1 / (2 * x + 1)` | `-1 / (2 * x + 1)` |
| `c0b5b884a885` | symbolic,n=2 | procedural | 11 → 11 | identity_control | `(x1 - x2) / (x1 + x2)` | `(x1 - x2) / (x1 + x2)` |
| `1553b60685f9` | shifted,n=4 | procedural | 41 → 37 | closed_form_equivalent | `1 / ((2 * x + 1) * (2 * x + 5)) - 4 / ((2 * x + 2) * (2 * x + 4)) + 3 / (2 * x + 3)^2` | `12 / ((2 * x + 1) * (2 * x + 2) * (2 * x + 3)^2 * (2 * x + 4) * (2 * x + 5))` |
| `0c03479b322e` | symbolic,n=4 | procedural | 65 → 61 | closed_form_equivalent | `construction {"kind": "symbolic", "n": 4}` | `(61 leaves; hand_derived_closed_form)` |
| `6caa42e2b8f2` | literal-4 | literal | 65 → 61 | closed_form_equivalent | `(a-b)/(a+b)*(c-d)/(c+d)-(a-c)/(a+c)*(b-d)/(b+d)+(a-d)/(a+d)*(b-c)/(b+c)` | `(a-b)*(a-c)*(a-d)*(b-c)*(b-d)*(c-d)/((a+b)*(a+c)*(a+d)*(b+c)*(b+d)*(c+d))` |
| `bd408918b74a` | shifted,n=6 | procedural | 267 → 65 | closed_form_equivalent | `construction {"kind": "shifted", "n": 6}` | `(65 leaves; hand_derived_closed_form)` |
| `09923645285e` | symbolic,n=6 | procedural | 383 → 151 | closed_form_equivalent | `construction {"kind": "symbolic", "n": 6}` | `(151 leaves; hand_derived_closed_form)` |
| `2793be1d557d` | shifted,n=8 | procedural | 1967 → 93 | closed_form_equivalent | `construction {"kind": "shifted", "n": 8}` | `(93 leaves; hand_derived_closed_form)` |

## schwarzian_invariance

Ancestry group `differential_invariants`; declared kinship to existing lineages: rational_differentiation (train, shared_theme).

Phenomenon: Schwarzian derivative: Mobius invariance hides behind third derivatives of a composition.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a868580dee68` | cubic,inner_mobius | procedural | 321 → 77 | closed_form_equivalent | `construction {"composition": "inner_mobius", "function": "cubic"}; ops ['differentiate_composed_three_times']` | `(77 leaves; hand_derived_closed_form)` |
| `3f0f16581321` | quartic,inner_mobius | procedural | 387 → 127 | closed_form_equivalent | `construction {"composition": "inner_mobius", "function": "quartic"}; ops ['differentiate_composed_three_times']` | `(127 leaves; hand_derived_closed_form)` |
| `27f3b7589a7c` | cubic,outer_mobius | procedural | 408 → 26 | closed_form_equivalent | `construction {"composition": "outer_mobius", "function": "cubic"}; ops ['differentiate_composed_three_times']` | `6 / (3 * x^2 + p) - 54 * x^2 / (3 * x^2 + p)^2` |
| `607856c6203b` | quartic,outer_mobius | procedural | 513 → 43 | closed_form_equivalent | `construction {"composition": "outer_mobius", "function": "quartic"}; ops ['differentiate_composed_three_times']` | `24 * x / (4 * x^3 + 2 * p * x) - 3 * (12 * x^2 + 2 * p)^2 / (2 * (4 * x^3 + 2 * p * x)^2)` |
| `e73dccb8f754` | rational,outer_mobius | procedural | 902 → 110 | closed_form_equivalent | `construction {"composition": "outer_mobius", "function": "rational"}; ops ['differentiate_composed_three_times']` | `(110 leaves; hand_derived_closed_form)` |
| `cd8590773775` | rational,inner_mobius | procedural | 1052 → 340 | closed_form_equivalent | `construction {"composition": "inner_mobius", "function": "rational"}; ops ['differentiate_composed_three_times']` | `(340 leaves; hand_derived_closed_form)` |
| `bcdc253d3907` | rational_cubic,outer_mobius | procedural | 1252 → 188 | closed_form_equivalent | `construction {"composition": "outer_mobius", "function": "rational_cubic"}; ops ['differentiate_composed_three_times']` | `(188 leaves; hand_derived_closed_form)` |
| `d7bd89ea5a79` | rational_cubic,inner_mobius | procedural | 1266 → 555 | closed_form_equivalent | `construction {"composition": "inner_mobius", "function": "rational_cubic"}; ops ['differentiate_composed_three_times']` | `(555 leaves; hand_derived_closed_form)` |

## selection_recursion

Ancestry group `rational_map_iteration`; declared kinship to existing lineages: none declared.

Phenomenon: Iterated selection map: the single-quotient form can be larger than the nested recursion.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `13627b3bd6f4` | generations=1,symbolic | procedural | 39 → 44 | single_quotient_normal_form | `p * (a * p + b * (1 - p)) / (a * p^2 + 2 * b * p * (1 - p) + c * (1 - p)^2)` | `(a * p^2 - b * p^2 + b * p) / (a * p^2 - 2 * b * p^2 + c * p^2 + 2 * b * p - 2 * c * p + c)` |
| `1815d268771d` | generations=2,numeric | procedural | 187 → 35 | single_quotient_normal_form | `construction {"fitness": "numeric", "generations": 2}` | `(p^4 + 8 * p^3 + 14 * p^2 + 4 * p) / (4 * p^3 + 14 * p^2 + 8 * p + 1)` |
| `cbb8a780f1f7` | generations=2,symbolic | procedural | 300 → 314 | single_quotient_normal_form | `construction {"fitness": "symbolic", "generations": 2}` | `(314 leaves; kernel_cancel_normal_form)` |
| `5cce846331e8` | generations=2,additive | procedural | 380 → 95 | single_quotient_normal_form | `construction {"fitness": "additive", "generations": 2}` | `(95 leaves; kernel_cancel_normal_form)` |
| `3b3790400f88` | generations=3,numeric | procedural | 1143 → 75 | single_quotient_normal_form | `construction {"fitness": "numeric", "generations": 3}` | `(75 leaves; kernel_cancel_normal_form)` |
| `54919da529cc` | generations=3,symbolic | procedural | 2129 → 2872 | single_quotient_normal_form | `construction {"fitness": "symbolic", "generations": 3}` | `(2872 leaves; kernel_cancel_normal_form)` |
| `5c6c62877f3d` | generations=3,additive | procedural | 2699 → 379 | single_quotient_normal_form | `construction {"fitness": "additive", "generations": 3}` | `(379 leaves; kernel_cancel_normal_form)` |
| `845ec9936ffd` | generations=4,numeric | procedural | 6881 → 155 | single_quotient_normal_form | `construction {"fitness": "numeric", "generations": 4}` | `(155 leaves; kernel_cancel_normal_form)` |

## sequential_bayes

Ancestry group `linear_fractional_iteration`; declared kinship to existing lineages: none declared.

Phenomenon: Sequential normalization nests the prior; a batch update has one normalizer.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `e3da349389ff` | n=3,odds | procedural | 145 → 17 | closed_form_equivalent | `construction {"likelihood_ratio": true, "observations": 3}` | `p * r1 * r2 * r3 / (p * r1 * r2 * r3 - p + 1)` |
| `e0a2b842203d` | n=3 | procedural | 184 → 22 | closed_form_equivalent | `construction {"likelihood_ratio": false, "observations": 3}` | `a1 * a2 * a3 * p / (a1 * a2 * a3 * p + b1 * b2 * b3 * (1 - p))` |
| `57ed6aa8d2ee` | n=4,odds | procedural | 442 → 19 | closed_form_equivalent | `construction {"likelihood_ratio": true, "observations": 4}` | `p * r1 * r2 * r3 * r4 / (p * r1 * r2 * r3 * r4 - p + 1)` |
| `141e613697a5` | n=4 | procedural | 562 → 25 | closed_form_equivalent | `construction {"likelihood_ratio": false, "observations": 4}` | `a1 * a2 * a3 * a4 * p / (a1 * a2 * a3 * a4 * p + b1 * b2 * b3 * b4 * (1 - p))` |
| `fcfd1ec886f3` | n=5,odds | procedural | 1333 → 21 | closed_form_equivalent | `construction {"likelihood_ratio": true, "observations": 5}` | `p * r1 * r2 * r3 * r4 * r5 / (p * r1 * r2 * r3 * r4 * r5 - p + 1)` |
| `029b7da56a02` | n=5 | procedural | 1696 → 28 | closed_form_equivalent | `construction {"likelihood_ratio": false, "observations": 5}` | `a1 * a2 * a3 * a4 * a5 * p / (a1 * a2 * a3 * a4 * a5 * p + b1 * b2 * b3 * b4 * b5 * (1 - p))` |
| `1a499055cfc4` | n=6,odds | procedural | 4006 → 23 | closed_form_equivalent | `construction {"likelihood_ratio": true, "observations": 6}` | `p * r1 * r2 * r3 * r4 * r5 * r6 / (p * r1 * r2 * r3 * r4 * r5 * r6 - p + 1)` |
| `62d6cb420c51` | n=6 | procedural | 5098 → 31 | closed_form_equivalent | `construction {"likelihood_ratio": false, "observations": 6}` | `a1 * a2 * a3 * a4 * a5 * a6 * p / (a1 * a2 * a3 * a4 * a5 * a6 * p + b1 * b2 * b3 * b4 * b5 * b6 * (1 - p))` |

## sherman_morrison

Ancestry group `matrix_rational_identities`; declared kinship to existing lineages: rank_one_determinant (validation, same_mechanism).

Phenomenon: A Sherman-Morrison diagonal entry over a common determinant.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `11a6c799feb5` | literal-2 | literal | 27 → 20 | closed_form_equivalent | `1/a1-(u1/a1)*(v1/a1)/(1+u1*v1/a1+u2*v2/a2)` | `(a2+u2*v2)/(a1*a2+u1*v1*a2+u2*v2*a1)` |
| `375a31c52e5c` | n=5,entry=00,update_to_quotient | procedural | 45 → 75 | common_denominator_form | `1 / a1 - u1 * v1 / (a1^2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + u5 * v5 / a5 + 1))` | `(75 leaves; hand_derived_closed_form)` |
| `6da599aaccee` | n=4,entry=01,adjugate_to_update | procedural | 227 → 38 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 1], "n": 4}` | `-u1 * v2 / (a1 * a2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + 1))` |
| `d7eb65dcb9f2` | n=4,entry=00,adjugate_to_update | procedural | 241 → 39 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 0], "n": 4}` | `1 / a1 - u1 * v1 / (a1^2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + 1))` |
| `fd53965977fc` | n=5,entry=01,adjugate_to_update | procedural | 621 → 44 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 1], "n": 5}` | `-u1 * v2 / (a1 * a2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + u5 * v5 / a5 + 1))` |
| `bbf88ce8785d` | n=5,entry=00,adjugate_to_update | procedural | 687 → 45 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 0], "n": 5}` | `1 / a1 - u1 * v1 / (a1^2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + u5 * v5 / a5 + 1))` |
| `90621b913ecb` | n=6,entry=01,adjugate_to_update | procedural | 1583 → 50 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 1], "n": 6}` | `-u1 * v2 / (a1 * a2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + u5 * v5 / a5 + u6 * v6 / a6 + 1))` |
| `35966f867dcb` | n=6,entry=00,adjugate_to_update | procedural | 1805 → 51 | closed_form_equivalent | `construction {"direction": "adjugate_to_update", "entry": [0, 0], "n": 6}` | `1 / a1 - u1 * v1 / (a1^2 * (u1 * v1 / a1 + u2 * v2 / a2 + u3 * v3 / a3 + u4 * v4 / a4 + u5 * v5 / a5 + u6 * v6 / a6 + 1))` |

## somos_recurrence

Ancestry group `laurent_phenomenon`; declared kinship to existing lineages: none declared.

Phenomenon: Quadratic recurrences with hidden exact division (Laurent phenomenon).

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `e486a2ac177f` | somos5,n=6 | procedural | 11 → 11 | laurent_normal_form | `(b * f + c * d) / a` | `(b * f + c * d) / a` |
| `262b338609b0` | somos5,n=7 | procedural | 20 → 21 | laurent_normal_form | `(d * f + c * (b * f + c * d) / a) / b` | `(a * d * f + b * c * f + c^2 * d) / (a * b)` |
| `db7519bf74db` | literal-somos4 | literal | 20 → 20 | laurent_normal_form | `(((d*b+c^2)/a)*c+d^2)/b` | `(b*c*d+c^3+a*d^2)/(a*b)` |
| `ba69a7b543c5` | somos5,n=8 | procedural | 38 → 37 | laurent_normal_form | `(f * (b * f + c * d) / a + d * (d * f + c * (b * f + c * d) / a) / b) / c` | `(a * d^2 * f + b^2 * f^2 + 2 * b * c * d * f + c^2 * d^2) / (a * b * c)` |
| `0bb5677d42d2` | somos4,n=7,coefficients | procedural | 50 → 72 | laurent_normal_form | `(d * p * (d^2 * q + c * p * (b * d * p + c^2 * q) / a) / b + q * (b * d * p + c^2 * q)^2 / a^2) / c` | `(72 leaves; kernel_cancel_normal_form)` |
| `c53ab7bc87ae` | somos5,n=9,coefficients | procedural | 90 → 128 | laurent_normal_form | `construction {"coefficients": true, "recurrence": "somos5", "term": 9}` | `(128 leaves; kernel_cancel_normal_form)` |
| `bda0aa67f2bd` | somos5,n=10 | procedural | 146 → 161 | laurent_normal_form | `construction {"coefficients": false, "recurrence": "somos5", "term": 10}` | `(161 leaves; kernel_cancel_normal_form)` |
| `75135dcca97a` | somos4,n=9 | procedural | 148 → 182 | laurent_normal_form | `construction {"coefficients": false, "recurrence": "somos4", "term": 9}` | `(182 leaves; kernel_cancel_normal_form)` |

## stereographic

Ancestry group `rational_parametrizations`; declared kinship to existing lineages: none declared.

Phenomenon: Rational sphere parametrization: denominators (1+|p|^2) cancel or factor out.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `a4b373dc5fa1` | sphere_dim=2,chordal | procedural | 101 → 37 | closed_form_equivalent | `construction {"identity": "chordal", "sphere_dimension": 2}` | `4 * ((u1 - r1)^2 + (u2 - r2)^2) / ((r1^2 + r2^2 + 1) * (u1^2 + u2^2 + 1))` |
| `0cade644b27c` | sphere_dim=4,norm | procedural | 118 → 1 | hidden_constant | `construction {"identity": "norm", "sphere_dimension": 4}` | `1` |
| `745d7b667aa0` | sphere_dim=3,dot | procedural | 140 → 52 | closed_form_equivalent | `construction {"identity": "dot", "sphere_dimension": 3}` | `1 - 2 * ((u1 - r1)^2 + (u2 - r2)^2 + (u3 - r3)^2) / ((r1^2 + r2^2 + r3^2 + 1) * (u1^2 + u2^2 + u3^2 + 1))` |
| `7b2a4f61922e` | sphere_dim=3,chordal | procedural | 160 → 50 | closed_form_equivalent | `construction {"identity": "chordal", "sphere_dimension": 3}` | `4 * ((u1 - r1)^2 + (u2 - r2)^2 + (u3 - r3)^2) / ((r1^2 + r2^2 + r3^2 + 1) * (u1^2 + u2^2 + u3^2 + 1))` |
| `8d37cdf3b46d` | sphere_dim=4,dot | procedural | 206 → 65 | closed_form_equivalent | `construction {"identity": "dot", "sphere_dimension": 4}` | `1 - 2 * ((u1 - r1)^2 + (u2 - r2)^2 + (u3 - r3)^2 + (u4 - r4)^2) / ((r1^2 + r2^2 + r3^2 + r4^2 + 1) * (u1^2 + u2^2 + u3^2 + u4^2 + 1))` |
| `1a3fc1677b30` | sphere_dim=4,chordal | procedural | 231 → 63 | closed_form_equivalent | `construction {"identity": "chordal", "sphere_dimension": 4}` | `4 * ((u1 - r1)^2 + (u2 - r2)^2 + (u3 - r3)^2 + (u4 - r4)^2) / ((r1^2 + r2^2 + r3^2 + r4^2 + 1) * (u1^2 + u2^2 + u3^2 + u4^2 + 1))` |
| `d6e4a0d197c3` | repeated_pole_change=2 | procedural | 279 → 1 | closed_form_equivalent | `construction {"repeats": 2}` | `u` |
| `70396041d260` | sphere_dim=5,dot | procedural | 284 → 78 | closed_form_equivalent | `construction {"identity": "dot", "sphere_dimension": 5}` | `(78 leaves; hand_derived_closed_form)` |
| `fd89b7c60c8d` | sphere_dim=5,chordal | procedural | 314 → 76 | closed_form_equivalent | `construction {"identity": "chordal", "sphere_dimension": 5}` | `(76 leaves; hand_derived_closed_form)` |
| `16bada2a313f` | repeated_pole_change=3 | procedural | 1980 → 11 | closed_form_equivalent | `construction {"repeats": 3}` | `u / (u^2 + v^2)` |

## thermodynamic_identities

Ancestry group `thermodynamics`; declared kinship to existing lineages: rational_differentiation (train, shared_theme).

Phenomenon: van der Waals inversion-curve combination T*P_T+V*P_V.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `6fa219e69867` | literal-inversion | literal | 31 → 19 | closed_form_equivalent | `t*r/(v-b)+v*(-r*t/(v-b)^2+2*a/v^3)` | `-r*t*b/(v-b)^2+2*a/v^2` |
| `c8934c120195` | van_der_waals,heat_capacity_difference | procedural | 33 → 36 | common_denominator_form | `-(r^2) * t / ((v - b)^2 * (2 * a / v^3 - r * t / (v - b)^2))` | `-(r^2) * t * v^3 / (2 * a * b^2 - r * t * v^3 - 4 * a * b * v + 2 * a * v^2)` |
| `a63cbf354244` | van_der_waals,reduced_form | procedural | 39 → 16 | closed_form_equivalent | `27 * b^2 * (8 * a * y / (27 * b * (3 * b * x - b)) - a / (9 * b^2 * x^2)) / a` | `8 * y / (3 * x - 1) - 3 / x^2` |
| `7f78346aa558` | berthelot,inversion | procedural | 44 → 52 | common_denominator_form | `t * (r / (v - b) + a / (t^2 * v^2)) + v * (2 * a / (t * v^3) - r * t / (v - b)^2)` | `(3 * a * b^2 - b * r * t^2 * v^2 - 6 * a * b * v + 3 * a * v^2) / (b^2 * t * v^2 - 2 * b * t * v^3 + t * v^4)` |
| `07f7816d9d8a` | berthelot,heat_capacity_difference | procedural | 46 → 98 | common_denominator_form | `-t * (r / (v - b) + a / (t^2 * v^2))^2 / (2 * a / (t * v^3) - r * t / (v - b)^2)` | `(98 leaves; kernel_cancel_normal_form)` |
| `06b4c46fc859` | clausius,inversion | procedural | 48 → 183 | common_denominator_form | `t * (r / (v - b) + a / (t^2 * (c + v)^2)) + v * (2 * a / (t * (c + v)^3) - r * t / (v - b)^2)` | `(183 leaves; kernel_cancel_normal_form)` |
| `42519548558a` | clausius,heat_capacity_difference | procedural | 50 → 260 | common_denominator_form | `-t * (r / (v - b) + a / (t^2 * (c + v)^2))^2 / (2 * a / (t * (c + v)^3) - r * t / (v - b)^2)` | `(260 leaves; kernel_cancel_normal_form)` |

## triangle_centers

Ancestry group `distance_geometry`; declared kinship to existing lineages: none declared.

Phenomenon: Triangle centres from Cramer solutions: distances and collinearities hide closed forms or zeros.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `afdffef40ec8` | euler_ratio,full | procedural | 159 → 1 | hidden_zero | `construction {"frame": "full", "identity": "euler_ratio"}` | `0` |
| `926e913a9209` | equidistant,full | procedural | 337 → 1 | hidden_zero | `construction {"frame": "full", "identity": "equidistant"}` | `0` |
| `15f4d363778b` | nine_point,full | procedural | 509 → 1 | hidden_zero | `construction {"frame": "full", "identity": "nine_point"}` | `0` |
| `6f6c725ddf16` | euler_collinear,full | procedural | 620 → 1 | hidden_zero | `construction {"frame": "full", "identity": "euler_collinear"}` | `0` |
| `818bded57a0d` | circumsphere,anchored,pair=(0, 1) | procedural | 745 → 1 | hidden_zero | `construction {"frame": "anchored", "identity": "circumsphere_equidistant", "pair": [0, 1]}` | `0` |
| `42e1250168ed` | circumsphere,anchored,pair=(2, 3) | procedural | 757 → 1 | hidden_zero | `construction {"frame": "anchored", "identity": "circumsphere_equidistant", "pair": [2, 3]}` | `0` |
| `66aed6eb4480` | circumsphere,full,pair=(2, 3) | procedural | 2017 → 1 | hidden_zero | `construction {"frame": "full", "identity": "circumsphere_equidistant", "pair": [2, 3]}` | `0` |
| `dcf831cac75b` | circumsphere,full,pair=(0, 1) | procedural | 2017 → 1 | hidden_zero | `construction {"frame": "full", "identity": "circumsphere_equidistant", "pair": [0, 1]}` | `0` |

## velocity_addition

Ancestry group `linear_fractional_iteration`; declared kinship to existing lineages: continued_fraction_coordinates (test, shared_theme).

Phenomenon: Each nested addition doubles the tree; the closed form is a ratio of symmetric sums.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `d6baf0c9308a` | n=6,alternating | procedural | 359 → 290 | closed_form_equivalent | `construction {"alternating": true, "n": 6}` | `(290 leaves; hand_derived_closed_form)` |
| `d3fe5e59f357` | n=7 | procedural | 600 → 574 | closed_form_equivalent | `construction {"alternating": false, "n": 7}` | `(574 leaves; hand_derived_closed_form)` |
| `eeea9c81f04f` | n=7,alternating | procedural | 726 → 641 | closed_form_equivalent | `construction {"alternating": true, "n": 7}` | `(641 leaves; hand_derived_closed_form)` |
| `aa2ca7a8c3d6` | n=8 | procedural | 1208 → 1277 | closed_form_equivalent | `construction {"alternating": false, "n": 8}` | `(1277 leaves; hand_derived_closed_form)` |
| `0f3c0613e361` | n=8,alternating | procedural | 1463 → 1409 | closed_form_equivalent | `construction {"alternating": true, "n": 8}` | `(1409 leaves; hand_derived_closed_form)` |
| `1161bdc603ec` | n=9 | procedural | 2424 → 2812 | closed_form_equivalent | `construction {"alternating": false, "n": 9}` | `(2812 leaves; hand_derived_closed_form)` |
| `a27684a7d8f6` | n=9,alternating | procedural | 2934 → 3072 | closed_form_equivalent | `construction {"alternating": true, "n": 9}` | `(3072 leaves; hand_derived_closed_form)` |
| `b6afea646460` | n=10 | procedural | 4856 → 6139 | closed_form_equivalent | `construction {"alternating": false, "n": 10}` | `(6139 leaves; hand_derived_closed_form)` |
| `07ee881bdd04` | n=10,alternating | procedural | 5879 → 6656 | closed_form_equivalent | `construction {"alternating": true, "n": 10}` | `(6656 leaves; hand_derived_closed_form)` |
| `6c2fd734b06c` | n=11 | procedural | 9720 → 13306 | closed_form_equivalent | `construction {"alternating": false, "n": 11}` | `(13306 leaves; hand_derived_closed_form)` |

## wronskian_reciprocals

Ancestry group `reciprocal_determinants`; declared kinship to existing lineages: vandermonde_determinant (validation, special_case), rational_differentiation (train, shared_theme).

Phenomenon: Derivative matrix of reciprocal functions; the determinant is a Vandermonde product over high pole powers.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `83b8c44fef9d` | n=2,numeric_roots | procedural | 20 → 10 | closed_form_equivalent | `1 / (x^2 * (x - 1)) - 1 / (x * (x - 1)^2)` | `-1 / (x^2 * (x - 1)^2)` |
| `fbea745914d1` | kernel_derivatives,n=2 | procedural | 32 → 21 | closed_form_equivalent | `1 / ((x - a)^2 * (x - b)) - 1 / ((x - a) * (x - b)^2)` | `-(b - a) / ((x - a)^2 * (x - b)^2)` |
| `74406c092212` | n=3,numeric_roots | procedural | 91 → 15 | closed_form_equivalent | `construction {"n": 3, "numeric_roots": true}` | `-4 / (x^3 * (x - 2)^3 * (x - 1)^3)` |
| `dc4dba5f1671` | kernel_derivatives,n=3 | procedural | 139 → 38 | closed_form_equivalent | `construction {"derivatives": "kernel", "n": 3}; ops ['differentiate_rows_in_x']` | `-2 * (b - a) * (c - a) * (c - b) / ((x - a)^3 * (x - b)^3 * (x - c)^3)` |
| `1263d1c13fc7` | n=4,numeric_roots | procedural | 481 → 20 | closed_form_equivalent | `construction {"n": 4, "numeric_roots": true}` | `144 / (x^4 * (x - 3)^4 * (x - 2)^4 * (x - 1)^4)` |
| `b9f42ed9a08b` | kernel_derivatives,n=4 | procedural | 721 → 60 | closed_form_equivalent | `construction {"derivatives": "kernel", "n": 4}; ops ['differentiate_rows_in_x']` | `12 * (b - a) * (c - a) * (d - a) * (c - b) * (d - b) * (d - c) / ((x - a)^4 * (x - b)^4 * (x - c)^4 * (x - d)^4)` |
| `114ec954f8d6` | n=5,numeric_roots | procedural | 3001 → 25 | closed_form_equivalent | `construction {"n": 5, "numeric_roots": true}` | `82944 / (x^5 * (x - 4)^5 * (x - 3)^5 * (x - 2)^5 * (x - 1)^5)` |
| `32237f3934db` | n=5 | procedural | 4441 → 87 | closed_form_equivalent | `construction {"n": 5, "numeric_roots": false}` | `(87 leaves; hand_derived_closed_form)` |

## yablonskii_vorobev

Ancestry group `painleve_polynomials`; declared kinship to existing lineages: none declared.

Phenomenon: Yablonskii-Vorob'ev step from Q1=z to Q2.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `9ce8db5abe62` | literal-2 | literal | 5 → 5 | polynomial_endpoint | `(z*z^2-4*(z*0-1))/1` | `z^3+4` |
| `6e3bdaf80f68` | n=5,expanded | procedural | 148 → 35 | polynomial_endpoint | `construction {"form": "expanded", "step": 5}; ops ['recurrence_polynomials_precomputed']` | `z^21 + 280 * z^18 + 18480 * z^15 + 627200 * z^12 - 17248000 * z^9 + 1448832000 * z^6 + 19317760000 * z^3 - 38635520000` |
| `995fdfb2889a` | n=7,expanded | procedural | 258 → 60 | polynomial_endpoint | `construction {"form": "expanded", "step": 7}; ops ['recurrence_polynomials_precomputed']` | `(60 leaves; kernel_polynomial_division_recurrence)` |
| `dc9838dbbc4c` | n=8,expanded | procedural | 353 → 75 | polynomial_endpoint | `construction {"form": "expanded", "step": 8}; ops ['recurrence_polynomials_precomputed']` | `(75 leaves; kernel_polynomial_division_recurrence)` |
| `2731131f4fc9` | n=9,product | procedural | 374 → 87 | polynomial_endpoint | `construction {"form": "product", "step": 9}; ops ['recurrence_polynomials_precomputed']` | `(87 leaves; kernel_polynomial_division_recurrence)` |
| `66c1934ce1ac` | n=10,product | procedural | 436 → 110 | polynomial_endpoint | `construction {"form": "product", "step": 10}; ops ['recurrence_polynomials_precomputed']` | `(110 leaves; kernel_polynomial_division_recurrence)` |
| `61129b8bf79c` | n=9,expanded | procedural | 446 → 87 | polynomial_endpoint | `construction {"form": "expanded", "step": 9}; ops ['recurrence_polynomials_precomputed']` | `(87 leaves; kernel_polynomial_division_recurrence)` |
| `ed14ff6df29b` | n=10,expanded | procedural | 523 → 110 | polynomial_endpoint | `construction {"form": "expanded", "step": 10}; ops ['recurrence_polynomials_precomputed']` | `(110 leaves; kernel_polynomial_division_recurrence)` |

## yang_baxter

Ancestry group `integrable_r_matrices`; declared kinship to existing lineages: none declared.

Phenomenon: Unitarity of the rational R-matrix on a symmetric state.

| Slot | Key | Method | Leaves in → ref | Role | Input (written or construction) | Reference |
|---|---|---|---|---|---|---|
| `f1b29a6ebf1e` | literal-unitarity | literal | 9 → 7 | closed_form_equivalent | `(u+1)*(-u+1)` | `1-u^2` |
| `abfe8aaab8f8` | ybe,polynomial,entry=(3, 5) | procedural | 16 → 1 | hidden_zero | `v * (u + 1) - u * (v + 1) + u - v` | `0` |
| `c8d64533171f` | ybe,polynomial,entry=(2, 4) | procedural | 16 → 1 | hidden_zero | `u * (v + 1) - v * (u + 1) - u + v` | `0` |
| `396db1ed8b37` | ybe,polynomial,entry=(1, 2) | procedural | 22 → 1 | hidden_zero | `u * (u - v + 1) - (u + 1) * (u - v) - v` | `0` |
| `c46cf9b77c38` | ybe,normalized,entry=(1, 2) | procedural | 54 → 1 | hidden_zero | `u / ((u + 1) * (v + 1)) - (u - v) / ((u - v + 1) * (v + 1)) - v / ((u + 1) * (u - v + 1) * (v + 1))` | `0` |
| `39f51cbf59b9` | ybe,normalized,entry=(3, 5) | procedural | 56 → 1 | hidden_zero | `v / ((u - v + 1) * (v + 1)) - u / ((u + 1) * (u - v + 1)) + (u - v) / ((u + 1) * (u - v + 1) * (v + 1))` | `0` |
| `5acba26d7754` | ybe,normalized,entry=(2, 4) | procedural | 57 → 1 | hidden_zero | `u / ((u + 1) * (u - v + 1)) - v / ((u - v + 1) * (v + 1)) - (u - v) / ((u + 1) * (u - v + 1) * (v + 1))` | `0` |

