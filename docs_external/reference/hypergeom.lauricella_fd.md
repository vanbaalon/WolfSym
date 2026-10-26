# hypergeom.lauricella_fd

> `hypergeom.lauricella_fd(a, b, c)`  
> Lauricella F_D^(d)(a; b_1..b_d; c; z_1..z_d) = Σ (a)_{|n|} Π(b_i)_{n_i}/((c)_{|n|} Π n_i!) z^n (b a list of d parameters).

*Module:* `wolfsymb.hypergeom`

## Details

- Singular locus: z_i = 0, z_i = 1, z_i = z_j; for d = 2 F_D is Appell's F1. Parameters left out stay symbolic (a, b1..bd, c); `b` is a list whose entries may be None.

## Examples

### Basic examples

```python
F = lauricella_fd(d=3)
F.rank, F.pfaffian().singular_locus()
```
```text
= (4, [z1, z2, z3, z1 - 1, z2 - 1, z3 - 1, z1 - z2, z1 - z3, z2 - z3])
```

```python
# b3 = 0 reduces F_D to F1 in the first two variables
H = lauricella_fd(R(1, 3), [R(1, 2), R(2, 7), 0], R(5, 4))
multi_eval(H, (-2, R(-3, 2), R(1, 5)), digits=20).value
```
```text
= 0.7920592339556141547924107188101030954297124159
```

### Options

```python
lauricella_fd(variables=symbols('p q'), d=2).rank
```
```text
= 3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variables` |  | `None` | the d variable symbols (default z1, ..., zd) |
| `d` | int \| None | `None` | the number of variables (default: len(b), else len(variables), else 3) |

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

[`hypergeom.appell_f1`](hypergeom.appell_f1.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
