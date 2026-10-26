# hypergeom.appell_f1

> `hypergeom.appell_f1(a, b1, b2, c)`  
> Appell F1(a; b1, b2; c; x, y) = Σ (a)_{m+n}(b1)_m(b2)_n/((c)_{m+n} m! n!) x^m y^n as a Horn series (parameters left out stay symbolic).

*Module:* `wolfsymb.hypergeom`

## Details

- Convergence max(|x|, |y|) < 1; the principal sheet is (C ∖ [1, ∞))² (the Euler-integral domain).
- Reductions used as oracles: F1(x, 0) = 2F1(a, b1; c; x), F1(x, x) = 2F1(a, b1 + b2; c; x), F1(a; b1, b2; b1 + b2; x, y) = (1 − y)^(−a) 2F1(a, b1; b1 + b2; (x − y)/(1 − y)) (DLMF 16.16).

## Examples

### Basic examples

```python
F = appell_f1()
F.rank, F.standard_monomials()
```
```text
= (3, [(0, 0), (0, 1), (1, 0)])
```

```python
F.pfaffian().singular_locus()
```
```text
= [x, y, x - 1, x - y, y - 1]
```

```python
H = appell_f1(R(1, 3), R(1, 2), R(2, 7), R(5, 4))
multi_eval(H, (R(1, 10), R(1, 20)), digits=30).value
```
```text
= 1.0179703828645983396677946177091967917782055286459205540553625002920299674459072
```

### Scope

```python
# outside the polydisk and on the diagonal (a component through the origin)
multi_eval(H, (-2, R(-3, 2)), digits=30).value
```
```text
= 0.79205923395561415479241071881010309542971241593559
```

```python
r = multi_eval(H, (-4, -4), digits=30)
r.ball.agrees(mpmath.hyp2f1(mpmath.mpf(1)/3, mpmath.mpf(1)/2 + mpmath.mpf(2)/7, 1.25, -4), 25)
```
```text
= False
```

### Options

```python
u, v = symbols('u v')
appell_f1(x=u, y=v).pfaffian().singular_locus()
```
```text
= [u, v, u - 1, u - v, v - 1]
```

### Properties and relations

```python
F.local_exponents()
```
```text
= {x: [0, 0, b2 - c + 1], y: [0, 0, b1 - c + 1], x - 1: [0, 0, c - a - b1 - 1], x - y: [0, 0, -b1 - b2], y - 1: [0, 0, c - a - b2 - 1], 'infinity': [a, a, b1 + b2]}
```

```python
F.resonant_locus()['conditions']
```
```text
= [c - b2 - 1, c - b1 - 1, a + b1 - c + 1, b1 + b2, a + b2 - c + 1, a - b1 - b2]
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

[`appellF1`](appellF1.md) · [`hypergeom.appell_f2`](hypergeom.appell_f2.md) · [`hypergeom.multi_eval`](hypergeom.multi_eval.md) · [`hypergeometric2F1`](hypergeometric2F1.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
