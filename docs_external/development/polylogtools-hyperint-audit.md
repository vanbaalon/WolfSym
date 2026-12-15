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
| Multiple polylogarithms Li_{m}(z⃗), Nielsen S_{n,p}, G ↔ Li | PLT eq. (3)-(6), HyperInt eq. (1.3) | `mpl_tools.g_to_li`, `li_to_g`, `nielsen` |
| Rescaling normal form G(a; z) = G(ka; kz), trailing-zero extraction | PLT eq. (64), `ExtractZeroes` | `mpl_tools.normalize_g`, `extract_zeros` |
| Lyndon decomposition of words | PLT `DecomposeToLyndonWords` | `mpl_tools.lyndon_decompose` |
| Coproduct components Δ_{n1,…,nk}, antipode, product projector ρ, cobracket δ, classical-polylog test (δ_{2,2}, δ_{p,n-p}) | PLT §6-7, eqs. (24)-(52) | `symbol_calculus.coproduct_component`, `antipode`, `product_projector`, `cobracket`, `is_classical` |
| Graph polynomials ψ, φ (masses, external momenta), spanning-forest polynomials | HyperInt `graphPolynomial`, `secondPolynomial`, `forestPolynomial` | `feynman_graph.graph_polynomial`, `second_polynomial`, `forest_polynomial` |
| Polynomial reduction and linear reducibility (Brown; compatibility graphs) | HyperInt `cgReduction`, `checkIntegrationOrder` | `feynman_graph.polynomial_reduction`, `linear_reducible_orders` |

## Next (larger tracks)

- Fibration basis of hyperlogarithms with letters rational in several variables (PLT `ToFibrationBasis`, HyperInt
  `fibrationBasis`, `transformWord`, `reglimWord`): the basis needed for multi-variable integration.
- Multi-variable `hyperInt` over (0, ∞)^n with symbolic letters, regularised limits of regularised limits (Panzer
  §2.5), contour deformation past positive letters; then parametric Feynman integrals with the ε-expansion of the
  integrand and divergences removed by partial integration (Panzer arXiv:1401.4361; `findDivergences`, `dimregPartial`).
- Single-valued MPLs with general letters (Schnetz's graphical functions, PLT `cG`, `cGIntegrate`).
