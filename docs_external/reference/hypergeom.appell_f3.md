# hypergeom.appell_f3

> `hypergeom.appell_f3(a1, a2, b1, b2, c)`  
> Appell F3(a1, a2; b1, b2; c; x, y) = Σ (a1)_m(a2)_n(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n.

*Module:* `wolfsymb.hypergeom`

## Details

- The radial (principal) continuation can differ from Mathematica's AppellF3 off the real axis: at (2 − i, 3 + i) the radial path gives Maple's value −1.8122092 + 0.3425970 i, Mathematica's −3.7786647 + 3.9434886 i is the path with one extra counterclockwise loop around y = 1 (Bezuglov et al. 2026, eq. 6.38).

## Examples

### Basic examples

```python
H = appell_f3(1, R(1, 2), R(1, 3), R(1, 4), R(1, 5))
r = multi_eval(H, ((2, -1), (3, 1)), digits=15)
r.value
```
```text
= -1.812209203765901158332793464496 + 0.342597012709676998622078389834*I
```

```python
r.germ.winding
```
```text
= {'x': 0.0, 'y': 0.0, 'x - 1': 0.3696967987972323, 'y - 1': -0.4207222633667779, 'x * y - x - y': 0.4251679776005533}
```

### Options

```python
u, v = symbols('u v')
appell_f3(x=u, y=v).pfaffian().singular_locus()
```
```text
= [u, v, u - 1, v - 1, u * v - u - v]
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

[`hypergeom.appell_f1`](hypergeom.appell_f1.md) · [`hypergeom.multi_continue`](hypergeom.multi_continue.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
