# Multiloop Feynman integrals

Tools for multiloop computations in quantum field theory: integration-by-parts reduction of Feynman integrals to
master integrals, Symanzik polynomials and scaleless sectors; symbol calculus for multiple polylogarithms and the
dimensions of integrable function spaces; intersection numbers of twisted cohomology (decomposition into masters,
differential equations). Canonical differential equations are being added.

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

## Intersection numbers

- [`intersection.twisted_dlog`](intersection.twisted_dlog.md) — ω = ∂_z log u for a twist u = Π P_i^γ_i.
- [`intersection.intersection_number`](intersection.intersection_number.md) — ⟨φ_L|φ_R⟩ for the twist with d log u = ω dz; forms by their coefficient of dz.
- [`intersection.intersection_matrix`](intersection.intersection_matrix.md) — the matrix C_ij = ⟨e_i|h_j⟩.
- [`intersection.decompose`](intersection.decompose.md) — the coefficients c with φ = Σ c_i e_i in twisted cohomology: c = ⟨φ|h⟩ C^(−1) (the master decomposition).
- [`intersection.connection_matrix`](intersection.connection_matrix.md) — Ω with ∂_x e_i = Σ_j Ω_ij e_j for the twist u(z, x): Ω = ⟨(∂_x + ω_x) e|h⟩ C^(−1), the differential equation of the integrals.
- [`intersection.count_masters`](intersection.count_masters.md) — the dimension of the twisted cohomology: the number of solutions of ω = 0 (Lee–Pomeransky).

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
