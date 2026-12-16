# PolyLogTools and HyperInt: what WolfSymb has, what it is adding

Audit of December 2026. Sources: C. Duhr, F. Dulat, *PolyLogTools — polylogs for the masses*, JHEP 08 (2019) 135,
arXiv:1904.07279; E. Panzer, *Algorithms for the symbolic integration of hyperlogarithms with applications to
Feynman integrals*, Comput. Phys. Commun. 188 (2015) 148, arXiv:1403.3385 (with the HyperInt README and source).
Every WolfSymb function that follows one of these papers cites it through the citation registry
(`wolfsymb.citations`), together with the papers the algorithm itself comes from.

## Already in WolfSymb

| Feature | PolyLogTools | HyperInt | WolfSymb |
|---|---|---|---|
| G, HPL, MZV, Euler sums: numerics | via GiNaC (`Ginsh`) | via external tools | native, Arb balls (`polylog.G`, `polylog.hpl`, `polylog.mzv`) |
| Shuffle, stuffle | `ShuffleG`, `StuffleLi` | `shuffle` | `polylog.shuffle`, `polylog.stuffle`, `hpl_algebra.shuffle_expand` |
| HPL ↔ G conventions | `HToG`, `GToH` | `convert` | automatic (`mpl` with letters 0, ±1 is an `hpl`) |
| Symbol, integrability, alphabet | `ComputeSymbol`, `IntegrabilityCondition`, `GetSymbolAlphabet` | — | `symbol_calculus.*` |
| Coaction | `Delta`, `CT` | — | `symbol_calculus.coaction` |
| Symbol → function | `FiberSymbol` | — | `symbol_calculus.lift_symbol` |
| MZV reduction | tables | `periodLookups` (MZV to weight 12, alternating to 8) | `zeta_reduce` (Data Mine, any weight in the cache) |
| Single-valued HPLs, sv map on MZVs | `cG`, `SV` (letters 0, 1 at the HPL level) | — | `svhpl`/`svmpl` heads, `zeta_sv`, reduction, S3 maps, conjugation |
| PSLQ | `RunPSLQ`, `PSLQFit` | — | `relations.find_integer_relation` |
| One-variable hyperlogarithm integration over [0, 1] | `GIntegrate` | `integrationStep` | `hyperint.hyperlogIntegrate` (constant letters) |
| Z-sums in series | eq. (66)-(67) | `MplSum` | `zSum`, `hpl_coefficient`, `zsum_stuffle` |

## Added in this round (C++ core, Python, Mathematica)

| Feature | Source | WolfSymb |
|---|---|---|
| Lyndon decomposition of G and HPLs | PLT `DecomposeToLyndonWords` | `mpl_tools.lyndon_decompose`, `WSLyndonDecompose` |
| Trailing zeros shuffled into powers of log z | PLT `ExtractZeroes` | `mpl_tools.extract_zeros`, `WSExtractZeroes` |
| G of the shapes (a^n), (0^(n−1), a) as log and Li_n | PLT eq. (3), `GToLi` (depth one) | `mpl_tools.to_classical`, `WSGToClassical` |
| Symbol product projector, antipode, cobracket δ_{p,q}, classical-polylogarithm test | PLT §7, eqs. (47)-(52) | `symbol_calculus.product_projector`, `antipode`, `cobracket`, `is_classical`; `WSSymbol…`, `WSClassicalQ` |
| Graph polynomials ψ, φ (masses, external momenta), spanning-forest polynomials | HyperInt `graphPolynomial`, `secondPolynomial`, `forestPolynomial` | `feynman_graph.*`, `WSGraphPolynomial`, `WSSecondPolynomial`, `WSForestPolynomial` |
| Polynomial reduction (simple and Fubini), linearly reducible orders | HyperInt `cgReduction`, `checkIntegrationOrder` | `feynman_graph.polynomial_reduction`, `linear_reducible_orders`; `WSPolynomialReduction`, `WSLinearReducibleOrders` |
| Single-valued HPLs, Koba–Nielsen shifts, Z-sums | PLT §9 (HPL level) | `hpl_algebra.sv_*`, `kn_*`, `zSum` (commit 4d84657) |
| Citations of every algorithm used | — | `wolfsymb.citations`, `WolfSymbCitations` |

Added after that (commit after 1b3c208):

| Feature | Source | WolfSymb |
|---|---|---|
| Symbolic integration over (0, ∞)^n with letters depending on the remaining variables | HyperInt `hyperInt`, `integrationStep` | `hyperlog.hyperint`, `WSHyperInt` (kite 6ζ(3), wheels 6ζ(3), 20ζ(5)) |
| Regularised limits and fibration of the constants | HyperInt `transformWord`, `reglimWord`, `fibrationBasis` | inside `hyperlog.hyperint` |
| Fibration basis of G, HPL, Li, log of rational functions, exact | PLT `ToFibrationBasis` (numerical fit of constants), HyperInt `fibrationBasis` | `hyperlog.fibration_basis`, `WSFibrationBasis` |
| Primitives of R(x) G(w; x); series of G at 0 | PLT `GIntegrate`, `ExpandPolyLogs`; HyperInt `integrate`, `series` | `hyperlog.primitive`, `hyperlog.g_series` |
| G ↔ Li_{m⃗}(x⃗), Nielsen S_{n,p} | PLT `GToLi`, `LiToG`, eq. (53) | `mpl_tools.g_to_li`, `li_to_g`, heads `multiPolyLog`, `nielsenPolyLog` |
| Coproduct components Δ_{n1,…,nk} | PLT `Delta[{…}, expr]` | `symbol_calculus.coproduct_component`, `WSCoproduct` |

Contour deformation and divergences (commit after f433d1e):

| Feature | Source | WolfSymb |
|---|---|---|
| Contour deformation past positive letters, exact; the iπ terms must cancel (checked) | HyperInt `breakUpContour`, Panzer Lemma 2.18 | inside `hyperlog.hyperint` |
| Spurious non-linear letters carried as formal d log P and rejected only if they survive | HyperInt `_hyper_ignore_nonlinear_polynomials` (which drops them unchecked) | inside `hyperlog.hyperint` |
| Divergent scalings of parametric integrands | HyperInt `findDivergences` | `hyperlog.find_divergences`, `WSFindDivergences` |
| Partial integration to convergent integrands | HyperInt `dimregPartial`, `dimregAll` | `hyperlog.dimreg`, `WSDimReg` |
| ε-expansion of parametric integrals and of Feynman integrals from the graph | HyperInt worksheets | `hyperlog.hyperint_eps`, `feynman_graph.feynman_integral`; `WSHyperIntEps`, `WSFeynmanIntegral` |

Limits: the scalings tested are those of {-1, 0, 1}^n (enough for Symanzik polynomials with Euclidean kinematics);
partial integration can produce spurious poles, which cost extra orders of the expansion (the massless box: 1/ε⁴
for a true 1/ε²).

Single-valued polylogarithms with arbitrary constant letters (commit after 01351ad):

| Feature | Source | WolfSymb |
|---|---|---|
| cG with arbitrary letters, numerics, expansion in G(z) G(z̄) | PLT `cG`, `cGToG` | head `svmpl`, `sv_mpl.sv_expand`, `WSSVGExpand` |
| ∂, ∂̄, complex conjugation, change of base point (and inversion) | PLT §9 | `sv_dz`, `sv_dzbar`, `sv_conjugate`, `sv_shift` |
| Single-valued primitives in z and z̄ | PLT `cGIntegrate` | `sv_integrate`, `WSSVGIntegrate` |
| Single-valued map on functions | PLT `SV` | `sv_map`, `WSSVMap` |
| Expansions at any point, ∫ d²z/π by residues | Schnetz arXiv:1302.6445 | `sv_series`, `sv_plane_integral` |

Graphical functions in D = 4 (Schnetz arXiv:1302.6445; HyperlogProcedures), commit after 57e2964:

| Feature | WolfSymb |
|---|---|
| External edges, products, permutations of 0, 1, z, appending an edge | `graphical.graphical_function`, `graphical_append`, `WSGraphicalFunction`, `WSGraphicalAppend` |
| φ⁴ periods through completion, all choices of 0, 1, ∞, z, factorisation at 3-vertex cuts | `graphical.phi4_period`, `WSPhi4Period` |

Every period tried through 5 loops, the zigzags (checked to 8 loops) and 8ζ(3)³ + 1063ζ(9)/9 at 6 loops are reproduced.

Nested harmonic sums (Vermaseren hep-ph/9806280; Kotikov, Velizhanin hep-ph/0501274), commit 89f2f1b:

| Feature | WolfSymb |
|---|---|
| S-sums at complex n, continuations from even and odd n, derivatives | heads `sSum`, `sSumEven`, `sSumOdd`; `SSum`, `SSumEven`, `SSumOdd`, `WSSSumD` |
| Laurent expansion at any integer, expansion at infinity | `harmonic_sums.ssum_series`, `WSSSumSeries` |
| Mellin representation in HPLs, products, Z-sums to S-sums | `ssum_mellin`, `ssum_stuffle`, `zsum_to_ssum`; `WSSSumMellin`, `WSSSumStuffle`, `WSZSumToSSum` |

Not yet: primitives with poles at z = z̄ (needed when two non-trivial graphical functions multiply; two of the 6-loop
periods), PLT's `GArgumentSimplify`/`NormalizeG`, and the coproduct of functions with
non-generic letters beyond what `coaction` covers.

## Next (larger tracks)

- Single-valued primitives with letters depending on z̄ (poles at z = z̄; generalised single-valued hyperlogarithms,
  Schnetz arXiv:2111.11246), other dimensions and propagator weights in graphical functions.
