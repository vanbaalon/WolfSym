# hypergeom.PfaffianSystem

> `hypergeom.PfaffianSystem.from_matrices(A, variables)`  
> a Pfaffian system from explicit matrices A_i (dY/dz_i = A_i Y), for systems not built from ratios.

*Module:* `wolfsymb.hypergeom`

## Examples

### Basic examples

```python
x, y = symbols('x y')
S = PfaffianSystem.from_matrices([[[R(1, 3)/(x - 1)]], [[R(1, 2)/(y - 1)]]], (x, y))
S.integrability(), S.singular_locus()
```
```text
= (True, [x - 1, y - 1])
```

### Options

```python
S = appell_f1().pfaffian()
T = PfaffianSystem(A=S.A, variables=S.variables, basis=S.basis, B=S.B, parameters=S.parameters)
T.rank, T.integrability()
```
```text
= (3, True)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `basis` | list | `'<factory>'` | ``basis``: the standard monomials theta^s (Y_s = theta^s F), ``B``: the theta-form matrices (theta_i Y = B[i] Y, A[i] = B[i] / z_i), ``variables``, ``parameters`` (symbols left free). Built by ``HornSeries.pfaffian()`` or directly from explicit matrices (``from_matrices``). |
| `B` | list | `'<factory>'` | ``basis``: the standard monomials theta^s (Y_s = theta^s F), ``B``: the theta-form matrices (theta_i Y = B[i] Y, A[i] = B[i] / z_i), ``variables``, ``parameters`` (symbols left free). Built by ``HornSeries.pfaffian()`` or directly from explicit matrices (``from_matrices``). |
| `parameters` | tuple | `'()'` | ``basis``: the standard monomials theta^s (Y_s = theta^s F), ``B``: the theta-form matrices (theta_i Y = B[i] Y, A[i] = B[i] / z_i), ``variables``, ``parameters`` (symbols left free). Built by ``HornSeries.pfaffian()`` or directly from explicit matrices (``from_matrices``). |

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

[`hypergeom.horn_pfaffian_system`](hypergeom.horn_pfaffian_system.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
