# hypergeom.appell_f4

> `hypergeom.appell_f4(a, b, c1, c2)`  
> Appell F4(a, b; c1, c2; x, y) = Σ (a)_{m+n}(b)_{m+n}/((c1)_m(c2)_n m! n!) x^m y^n.

*Module:* `wolfsymb.hypergeom`

## Details

- Singular locus xy((1 − x − y)² − 4xy) = 0; the radial path meets the conic for real x, y > 0 with √x + √y > 1 (BranchRequired there).
- Reduction (Bailey): F4(a, b; c, a+b−c+1; X(1−Y), Y(1−X)) = 2F1(a, b; c; X) 2F1(a, b; a+b−c+1; Y).

## Examples

### Basic examples

```python
F = appell_f4()
F.pfaffian().singular_locus()
```
```text
= [x, y, x^2 - 2 * x * y + y^2 - 2 * x - 2 * y + 1]
```

```python
F.in_convergence_region((0.2, 0.2)), F.in_convergence_region((0.3, 0.25))
```
```text
= (True, False)
```

```python
a, b, c = R(1, 3), R(2, 5), R(3, 4)
H = appell_f4(a, b, c, a + b - c + 1)
multi_eval(H, (R(-2, 3), R(-1, 2)), digits=30).value
```
```text
= 0.8924324227061336640746456984066677943759329199378406613639232699265
```

```python
evaluate(hypergeometric2F1(a, b, c, R(-1, 2)) * hypergeometric2F1(a, b, a + b - c + 1, R(-1, 3)), backend='arb', digits=30)
```
```text
= 0.892432422706133664074645698407
```

### Options

```python
u, v = symbols('u v')
appell_f4(x=u, y=v).pfaffian().singular_locus()
```
```text
= [u, v, u^2 - 2 * u * v + v^2 - 2 * u - 2 * v + 1]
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

[`hypergeom.appell_f2`](hypergeom.appell_f2.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
