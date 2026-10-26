# hypergeom.appell_f2

> `hypergeom.appell_f2(a, b1, b2, c1, c2)`  
> Appell F2(a; b1, b2; c1, c2; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c1)_m(c2)_n m! n!) x^m y^n.

*Module:* `wolfsymb.hypergeom`

## Details

- Singular locus xy(x−1)(y−1)(x+y−1) = 0; principal sheet: 1 outside the parallelogram spanned by 0, x, y (for real points max(0, x) + max(0, y) < 1).
- Reduction: F2(a; b1, b2; b1, c2; x, y) = (1 − x)^(−a) 2F1(a, b2; c2; y/(1 − x)).

## Examples

### Basic examples

```python
H = appell_f2(R(6, 5), R(7, 6), R(3, 2), R(-1, 2), R(-2, 7))
multi_eval(H, (R(-13, 11), R(4, 9)), digits=20).value
```
```text
= 9.1573405990372582824187870675
```

### Options

```python
u, v = symbols('u v')
appell_f2(x=u, y=v).pfaffian().singular_locus()
```
```text
= [u, v, u - 1, v - 1, u + v - 1]
```

### Applications

HyperPrecision (arXiv:2605.30216) Table 2 prints 9.15734059903726 and, at (-9/4, -11/6), 0.792005709611611


```python
multi_eval(H, (R(-9, 4), R(-11, 6)), digits=20).value
```
```text
= 0.79200570961161119754179148088774373518623148
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `x` |  | `None` | the symbol of the first variable (default: the symbol x) |
| `y` |  | `None` | the symbol of the second variable (default: the symbol y) |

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

[`hypergeom.appell_f1`](hypergeom.appell_f1.md) · [`hypergeom.appell_f4`](hypergeom.appell_f4.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
