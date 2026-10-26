# hypergeom.horn_pfaffian_system

> `hypergeom.horn_pfaffian_system(H)`  
> the Pfaffian system dY/dz_i = A_i Y of the Horn series H for Y = (θ^s F) over the standard monomials.

*Module:* `wolfsymb.hypergeom`

## Details

- Convention dY/dz_i = A_i Y: integrability is d_i A_j − d_j A_i − [A_i, A_j] = 0 with [A, B] = AB − BA (``integrability()``; ``integrability(sign=+1)`` tests the other sign).
- ``B`` holds the θ-form (θ_i Y = B_i Y); ``gauge(G)`` changes the basis (A ↦ G A G⁻¹ + (∂G) G⁻¹); ``residue(f)`` the residue matrix along a component, ``residue_at_infinity()`` (two variables).
- For F1 in the θ-basis A_x and A_y commute, so both sign conventions hold; for F2, F3, F4 only the correct one does.

## Examples

### Basic examples

```python
S = horn_pfaffian_system(appell_f2())
S.rank, S.basis
```
```text
= (4, [(0, 0), (0, 1), (1, 0), (0, 2)])
```

```python
S.integrability(), S.integrability(sign=+1)
```
```text
= (True, False)
```

```python
S.singular_locus()
```
```text
= [x, y, x - 1, y - 1, x + y - 1]
```

### Properties and relations

```python
S.residue(symbol('x') + symbol('y') - 1)
```
```text
= [[0, 0, 0, 0], [0, 0, 0, 0], [0, 0, 0, 0], [2 * a^2 * b2 + 2 * a * b2^2 - 2 * a * b2 * c1 - 2 * a * b2 * c2 + 4 * a * b2, 2 * a^2 + 4 * a * b2 - 2 * a * c1 - 5 * a * c2 - b1 * c2 + 2 * b2^2 - 2 * b2 * c1 - 5 * b2 * c2 + 3 * c1 * c2 + 3 * c2^2 + 7 * a + b1 + 7 * b2 - 3 * c1 - 9 * c2 + 6, 2 * b2^2 - 2 * b2 * c2 + 2 * b2, c1 - a - b1 - b2 + c2 - 2]]
```

## Algorithms and credits

- Operators: L_i = Q_i(θ − e_i) − z_i P_i(θ) from c_{n+e_i}/c_n = P_i(n)/Q_i(n) (θ_i = z_i ∂_i, coefficients on
  the left). Gröbner basis: Buchberger in the rational θ-algebra Q(params)(z)⟨θ⟩ (graded reverse lexicographic
  order; Leibniz' rule θ^β c = Σ_γ C(β, γ) θ^γ(c) θ^{β−γ}); exact rational-function arithmetic. Pfaffian matrices
  by normal forms of θ_i θ^s; A_i = B_i/z_i. Horn's theorem for the convergence domain (J. Horn, Math. Ann. 34
  (1889); H. M. Srivastava, P. W. Karlsson, *Multiple Gaussian Hypergeometric Series*, 1985, §1.3–1.5).
- Series data: c_n = Π (α_j)_{l_j·n} / Π (β_k)_{m_k·n} with l, m ∈ {0,1}^d; |(α)_s| ≤ s!(s+1)^{A−1},
  |(β)_s| ≥ s!/(C_β (s+1)^{δ}) (δ = 1 − Re β), factorial balance by multinomial bounds, so the tail beyond total
  degree N is at most C (N+1)^p g^N/(1 − q) (g = max G_i |z_i| < 1); summed in Arb ball arithmetic.
- Transport: on a segment z(t) the system becomes D(z(t)) Y' = N(t) Y; Taylor steps inside certified root-free
  disks of D (Braess–Hadeler inclusion), coefficients by recurrence in floating point, the error through the
  residual q = D Y_N' − N Y_N and the Cauchy majorant bound ‖e(h)‖ ≤ (1 − h/ρ')^{−(Mρ'+1)} B Σ ‖q_m‖ h^{m+1}/(m+1);
  precision escalation (NumGfun design: M. Mezzarobba, arXiv:1002.3077, arXiv:1607.01967).
- Literature for the multivariate strategy: S. Banik, S. Bera, *HyperPrecision* (arXiv:2605.30216, 2026);
  M. A. Bezuglov, B. A. Kniehl, A. I. Onishchenko, O. L. Veretin, *Numerical analytical continuation of
  multivariate hypergeometric functions*, Nucl. Phys. B 1030 (2026) 117627; B. Ananthanarayan, S. Bera, S. Friot,
  T. Pathak, *Olsson.wl & ROC2.wl*, CPC 300 (2024) 109162; S. Bera, T. Pathak, CPC (2024) 109386
  (arXiv:2403.02237). DLMF 16.13–16.16. No code from these packages is used.

## Related functions

[`hypergeom.horn_series`](hypergeom.horn_series.md) · [`hypergeom.multi_transport`](hypergeom.multi_transport.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
