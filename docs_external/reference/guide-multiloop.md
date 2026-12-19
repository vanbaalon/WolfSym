# Multiloop Feynman integrals

Tools for multiloop computations in quantum field theory: integration-by-parts reduction of Feynman integrals to
master integrals, Symanzik polynomials and scaleless sectors; symbol calculus for multiple polylogarithms and the
dimensions of integrable function spaces; intersection numbers of twisted cohomology (decomposition into masters,
differential equations); differential equations for Feynman integrals (gauge transformations, Fuchsian and ε-form
checks, the constant ε-factorising gauge, canonical solutions in multiple polylogarithms); harmonic polylogarithms
(shuffle algebra, values at 1, argument transformations, series) and Brown's single-valued HPLs.

## IBP reduction

- [`ibp.Family`](ibp.Family.md) — an integral family I(a) = ∫ Π d^d k / Π D_b^(a_b): loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators (irreducible numerators included) and the values {(p_i, p_j): number} of all external scalar products.
- [`ibp.Family.reduce`](ibp.Family.reduce.md) — the reduction of each target index tuple to master integrals, exact in d.
- [`ibp.Family.sector_is_zero`](ibp.Family.sector_is_zero.md) — whether a sector (an index tuple, or a bit mask with bit b set when a_b > 0) is scaleless.
- [`ibp.Family.symanzik`](ibp.Family.symanzik.md) — (U, F), the Symanzik polynomials in the Feynman parameters x1, …, xN.

## Symbol calculus

- [`symbol_calculus.symbol_of`](symbol_calculus.symbol_of.md) — the symbol of e as Σ c SB(l1, …, ln): log, polyLog(n, x), mpl(y, a1, …) = G(a1, …; y), hpl(x, a1, …), their products and sums.
- [`symbol_calculus.SB`](symbol_calculus.SB.md) — the tensor l1 ⊗ … ⊗ ln as an expression (entries are re-factored into letters by the other functions).
- [`symbol_calculus.alphabet`](symbol_calculus.alphabet.md) — the distinct letters of a symbol.
- [`symbol_calculus.integrability_failures`](symbol_calculus.integrability_failures.md) — the positions p where Σ c dlog l_p ∧ dlog l_(p+1) ⊗ (rest) ≠ 0; empty when s is integrable.
- [`symbol_calculus.is_integrable`](symbol_calculus.is_integrable.md) — whether the symbol satisfies the integrability condition at every adjacent pair.
- [`symbol_calculus.symbol_derivative`](symbol_calculus.symbol_derivative.md) — the symbol of ∂F/∂x: Σ c (∂_x log l_n) SB(l1, …, l_(n−1)).
- [`symbol_calculus.last_entries`](symbol_calculus.last_entries.md) — the {n−1, 1} coproduct: [(last letter, symbol of weight n − 1)].
- [`symbol_calculus.symbol_shuffle`](symbol_calculus.symbol_shuffle.md) — the shuffle product of two symbols (the symbol of a product).
- [`symbol_calculus.integrable_dimensions`](symbol_calculus.integrable_dimensions.md) — dimensions of the spaces of integrable symbols of weights 1…w over the letters.
- [`symbol_calculus.integrable_basis`](symbol_calculus.integrable_basis.md) — an exact basis of the integrable symbols of weight w, as sums c SB(...) with rational c.
- [`symbol_calculus.lift_symbol`](symbol_calculus.lift_symbol.md) — a function whose symbol is s, as a polynomial in mpl(x, a1, …, an) = G(a1, …, an; x) in the fibration basis of the variable order.
- [`symbol_calculus.coaction`](symbol_calculus.coaction.md) — Goncharov's coaction Δ(f) = Σ c CT(f1, f2) of a polynomial in multiple polylogarithms.

## Intersection numbers

- [`intersection.twisted_dlog`](intersection.twisted_dlog.md) — ω = ∂_z log u for a twist u = Π P_i^γ_i.
- [`intersection.intersection_number`](intersection.intersection_number.md) — ⟨φ_L|φ_R⟩ for the twist with d log u = ω dz; forms by their coefficient of dz.
- [`intersection.intersection_matrix`](intersection.intersection_matrix.md) — the matrix C_ij = ⟨e_i|h_j⟩.
- [`intersection.decompose`](intersection.decompose.md) — the coefficients c with φ = Σ c_i e_i in twisted cohomology: c = ⟨φ|h⟩ C^(−1) (the master decomposition).
- [`intersection.connection_matrix`](intersection.connection_matrix.md) — Ω with ∂_x e_i = Σ_j Ω_ij e_j for the twist u(z, x): Ω = ⟨(∂_x + ω_x) e|h⟩ C^(−1), the differential equation of the integrals.
- [`intersection.count_masters`](intersection.count_masters.md) — the dimension of the twisted cohomology: the number of solutions of ω = 0 (Lee–Pomeransky).
- [`intersection.intersection_number_2`](intersection.intersection_number_2.md) — ⟨φ_L|φ_R⟩ of two-variable forms (coefficients of dz1 ∧ dz2) for the twist u, by recursive fibration.
- [`intersection.decompose_2`](intersection.decompose_2.md) — the coefficients c with φ = Σ c_i e_i for two-variable master forms e (left) and h (right).

## Differential equations

- [`feynman_de.gauge_transform`](feynman_de.gauge_transform.md) — A' = T^(−1) A T − T^(−1) ∂_x T, the matrix of the system for J = T^(−1) I.
- [`feynman_de.singular_points`](feynman_de.singular_points.md) — [(point or 'infinity', Poincaré rank, residue matrix)] for the finite poles (rational in the parameters) and infinity.
- [`feynman_de.is_fuchsian`](feynman_de.is_fuchsian.md) — whether every singular point, infinity included, is a simple pole.
- [`feynman_de.is_epsilon_form`](feynman_de.is_epsilon_form.md) — whether A = ε S(x) with S free of ε.
- [`feynman_de.epsilon_factor`](feynman_de.epsilon_factor.md) — a constant gauge T(ε) with T^(−1) A T = ε S(x), for a Fuchsian system with normalised eigenvalues; raises when none exists.
- [`feynman_de.solve_canonical`](feynman_de.solve_canonical.md) — the solution of a canonical system ∂_x I = ε Σ M_i/(x − x_i) I through ε^n as Goncharov polylogarithms; boundary[k] is the regularised value of the ε^k part at x = 0.
- [`feynman_de.balance`](feynman_de.balance.md) — the balance (1 − P) + k(x) P, k = (x − x2)/(x − x1), for a projector P; x1 or x2 may be "infinity".
- [`feynman_de.fuchsify`](feynman_de.fuchsify.md) — (A′, T) with A′ = gauge_transform(A, T, x) Fuchsian at every point, infinity included.
- [`feynman_de.normalize`](feynman_de.normalize.md) — (A′, T) for a Fuchsian A, with every residue eigenvalue in [−1/2, 1/2) at eps = 0.
- [`feynman_de.epsilon_form`](feynman_de.epsilon_form.md) — (A′, T) with A′ = gauge_transform(A, T, x) = ε S(x) in d log form: fuchsify, normalize, then the constant ε-factorising gauge.
- [`feynman_de.block_triangular`](feynman_de.block_triangular.md) — (P, sizes): a permutation matrix with gauge_transform(A, P, x) block-lower-triangular, the finest blocks by the dependency graph (strongly connected components, Tarjan), and their sizes.
- [`feynman_de.transport`](feynman_de.transport.md) — the certified transport matrix T with I(end) = T I(start) along a polygonal path, as rows of complex balls.

## Harmonic polylogarithms

- [`hpl_algebra.shuffle_expand`](hpl_algebra.shuffle_expand.md) — products of HPLs with the same argument written as sums of HPLs: H(u; x) H(v; x) = Σ_(w ∈ u ш v) H(w; x).
- [`hpl_algebra.at_one`](hpl_algebra.at_one.md) — H(word; 1) in multiple zeta values and alternating Euler sums, shuffle-regularised with H(0; 1) = H(1; 1) = 0.
- [`hpl_algebra.transform`](hpl_algebra.transform.md) — H(word; f(x)) as HPLs of x with MZV constants, for kind "1-x" (letters 0, 1), "-x" or "(1-x)/(1+x)".
- [`hpl_algebra.series`](hpl_algebra.series.md) — the expansion of H(word; x) at x = 0 through x^n, with powers of log x and exact rational coefficients.
- [`hpl_algebra.svhpl`](hpl_algebra.svhpl.md) — Brown's single-valued HPL L(word; z) (letters 0, 1) as Σ c hpl(z, u) hpl(conjugate(z), v) with MZV coefficients.

## Feynman graphs and linear reducibility

- [`feynman_graph.graph_polynomial`](feynman_graph.graph_polynomial.md) — the first Symanzik polynomial ψ = Σ over spanning trees T of Π_(e ∉ T) x_e, for edges (u, v) with vertices from 1.
- [`feynman_graph.polynomial_reduction`](feynman_graph.polynomial_reduction.md) — Brown's polynomial reduction: for each set of eliminated variables the reduced polynomials (None when no variable can be eliminated linearly); linear_reducible_orders lists integration orders in which every step is linear.

## Hyperlogarithm integration

- [`hyperlog.hyperint`](hyperlog.hyperint.md) — ∫_0^∞ … ∫_0^∞ expr d(variables[0]) … by hyperlogarithms (HyperInt's algorithm), the result in the fibration basis of keep (a number when keep is empty); a variable given as (x, 0, 1) is integrated over (0, 1).
- [`hyperlog.fibration_basis`](hyperlog.fibration_basis.md) — logs, G (mpl), hpl and polyLog of rational functions as Σ c Π_k mpl(variables[k], w_k) with the letters of w_k free of variables[0..k] (PolyLogTools' ToFibrationBasis, exact).
- [`hyperlog.hyperint_eps`](hyperlog.hyperint_eps.md) — ∫ over (0, ∞)^n of a sum of products of powers P_i(x)^(a_i + b_i ε) with integer a_i, as a Laurent series through ε^eps_order.
- [`feynman_graph.feynman_integral`](feynman_graph.feynman_integral.md) — the ε-expansion of the Euclidean integral ∏_l ∫ d^D k_l/π^(D/2) ∏_e (q_e² + m_e²)^(−ν_e) of a linearly reducible graph, times the normalisation (L loops).

## Words and the Lie coalgebra of symbols

- [`mpl_tools.lyndon_decompose`](mpl_tools.lyndon_decompose.md) — every G and HPL as a polynomial, under the shuffle product, in G (HPL) of Lyndon words; extract_zeros shuffles out trailing zeros, to_classical writes logarithms and Li_n.
- [`mpl_tools.g_to_li`](mpl_tools.g_to_li.md) — G without trailing zeros as polyLog, nielsenPolyLog(n, p, z) = S_{n,p}(z) or multiPolyLog(m1, …, mk, x1, …, xk) = Σ_{0<n1<…<nk} x1^n1 … xk^nk/(n1^m1 … nk^mk); li_to_g is the inverse. Both heads evaluate numerically through G.
- [`symbol_calculus.is_classical`](symbol_calculus.is_classical.md) — whether δ_(p,n−p) of the symbol of the weight-n function f vanishes for 2 ≤ p ≤ n − 2 (the criterion for classical polylogarithms); cobracket, product_projector and antipode give the pieces.
- [`symbol_calculus.coproduct_component`](symbol_calculus.coproduct_component.md) — the coproduct component Δ_{n1,…,nk}(f) as Σ c CT(f1, …, fk), fi of weight ni.

## Single-valued polylogarithms

- [`hpl_algebra.sv_reduce`](hpl_algebra.sv_reduce.md) — a single-valued combination of HPLs of z and z̄ (and of svhpl/svmpl heads of z, 1 − z, 1/z, … and their conjugates) as Σ c svhpl(z, w), read off from its holomorphic part.
- [`hpl_algebra.sv_transform`](hpl_algebra.sv_transform.md) — L_word(φ(z)) as Σ c svhpl(z, v) for kind '1-z', '1/z', 'z/(z-1)', '1-1/z', '1/(1-z)' or 'conj' (z → z̄); sv_transform_table gives {v: c}, sv_rewrite rewrites heads of these arguments.
- [`hpl_algebra.sv_at_one`](hpl_algebra.sv_at_one.md) — the shuffle-regularised L_word(1) in single-valued MZVs (basis 'zetaSV' for zetaSV(...)).
- [`hpl_algebra.sv_series`](hpl_algebra.sv_series.md) — the expansion of L_word(z) at 0 (Σ L^p c H(u; z) H(v; z̄), L = log|z|², u and v without trailing zeros), at 1 (in H(1 − z), L = log|1 − z|²) or at 'inf' (in H(1/z), L = −log|z|²); sv_expansion_at_zero gives [(p, u, v, c)].
- [`hpl_algebra.sv_diagonal`](hpl_algebra.sv_diagonal.md) — Σ_p L^p [z^n z̄^n] of the expansion at 0 for n ≥ 1, as powers of 1/n times zSum(n − 1, …) (products of nested sums stuffled).
- [`hpl_algebra.kn_shift`](hpl_algebra.kn_shift.md) — integration by parts with the Koba–Nielsen measure |z|^(2s−2)|1 − z|^(2t−2) d²z: an integrand g in svhpl(z, ·) with ∫ |z|² f = ∫ g (kind 'z') or ∫ |1 − z|² f = ∫ g ('1-z'); kn_crossing gives the folded crossing maps, kn_symmetrize the z ↔ z̄ projection.
- [`hpl_algebra.zeta_reg`](hpl_algebra.zeta_reg.md) — ζ(n + 2ε, b1, …, bk) = Σ_(m1 > m2 > …) m1^(−n−2ε) m2^(−b1) … continued to n ≤ 1, as a Laurent polynomial in ε through ε^0 (EulerGamma kept).
- [`sv_mpl.sv_expand`](sv_mpl.sv_expand.md) — single-valued multiple polylogarithms svmpl(z, a1, …, an) (PolyLogTools' cG) with arbitrary constant letters as sums of G(u; z) G(v; z̄).
- [`sv_mpl.sv_integrate`](sv_mpl.sv_integrate.md) — a single-valued primitive of Σ R(z, z̄) Π svmpl(z, w) in z, or in z̄ with wrt='zbar' (PolyLogTools' cGIntegrate).
- [`sv_mpl.sv_plane_integral`](sv_mpl.sv_plane_integral.md) — ∫_ℂ d²z/π expr, d²z = dRe z dIm z.
- [`sv_mpl.sv_plane_integral_sv`](sv_mpl.sv_plane_integral_sv.md) — ∫_ℂ d²u/π expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z.
- [`sv_mpl.sv_fibration`](sv_mpl.sv_fibration.md) — every svmpl(x, a1, …, an) with x and the letters rational in z, such as svmpl(1, 0, 1, z/(z − 1)), in svmpl(z, w) with letters free of z.
- [`sv_mpl.sv_log`](sv_mpl.sv_log.md) — log|u − a|² = svmpl(u, a) + svmpl(a, 0), as a function of u with the letter a.

## Nested harmonic sums

- [`harmonic_sums.ssum_series`](harmonic_sums.ssum_series.md) — the expansion of an expression in nested harmonic sums sSum(n, a1, …, ak) = Σ_{n ≥ i1 ≥ … ≥ ik ≥ 1} Π sign(a_j)^(i_j)/i_j^|a_j| (and zSum, and other functions of n) at any integer, or at 'oo'.
- [`harmonic_sums.ssum_mellin`](harmonic_sums.ssum_mellin.md) — (P, M), in harmonic polylogarithms of x, with S(n) = ∫₀¹ (xⁿ − 1)/(x − 1) P(x) dx + ∫₀¹ ((−x)ⁿ − 1)/(x + 1) M(x) dx.

## Graphical functions

- [`graphical.graphical_function`](graphical.graphical_function.md) — the four-dimensional graphical function of a graph with external vertices 0, 1, z: edges 1/(x_u − x_v)², internal vertices integrated with d⁴x/π², (x_z)² = z z̄, (x_z − x_1)² = (z − 1)(z̄ − 1).
- [`graphical.phi4_period`](graphical.phi4_period.md) — the period of a primitive φ⁴ graph or of its 4-regular completion; a graph with a vertex of more than four edges is used as it is (it must have 2(V − 1) edges).

## Tutorial

```python
from wolfsymb import symbols
from wolfsymb.ibp import Family
k, p1, p2 = symbols("k p1 p2")
tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2],
             {(p1, p1): 0, (p2, p2): 0, (p1, p2): 5/2})     # s = (p1 + p2)^2 = 5
r = tri.reduce([(1, 1, 1)])
r.masters                                    # [(1, 0, 1)]: the bubble in s
r.rule((1, 1, 1))                            # {(1, 0, 1): -2 (d - 3)/(5 (d - 4))}
```
