# hypergeom.multi_germ

> `hypergeom.multi_germ(H, point, digits=30)`  
> the principal germ (MultiGerm) of H at the point.

*Module:* `wolfsymb.hypergeom`

## Details

- The series is summed at a scaled point s·point with a certified tail bound, then carried to the point by Pfaffian transport along the radial segment; points on a component through the origin use the restricted system. Equivalent to multi_eval(H, point).germ.

## Examples

### Basic examples

```python
g = multi_germ(H, (R(1, 2), R(1, 4)), digits=20)
g.Y
```
```text
= [CBall([1.11407366825024004212124460508318882105992879 +/- 2.76e-45] + [+/- 2.76e-45]*I), CBall([0.028835343661602247622916411693795073748479738 +/- 3.09e-46] + [+/- 3.09e-46]*I), CBall([0.127650032391393451218718293820603704996690261 +/- 7.83e-46] + [+/- 7.83e-46]*I)]
```

```python
g.winding
```
```text
= {'x': 0.0, 'y': 0.0, 'x - 1': 0.0, 'x - y': 0.0, 'y - 1': 0.0}
```

### Options

```python
vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}
F = appell_f1()
multi_germ(F, (R(1, 2), R(1, 4)), digits=20, values=vals).value
```
```text
= [1.11407366825024004212124460508318882105992879 +/- 2.76e-45] + [+/- 2.76e-45]*I
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `values` |  | `None` | parameter values {name or symbol: number} that override those stored in H (symbolic parameters must get values for the numerics) |

## Errors

- `E_UNSUPPORTED_DOMAIN`: a path through the singular locus, symbolic parameters, a malformed point
- `E_BRANCH_REQUIRED`: the radial path to the target meets the singular locus (a cut): give a path
- `E_NO_CERTIFIED_METHOD`: a point on a singular component not through the origin, or ratios outside the Pochhammer form of the certified tail bound
- `E_PARAMETER_POLE`: a lower parameter at a non-positive integer
- `E_RESONANCE`: a parameter point where the generic Pfaffian matrices are infinite and the rank changes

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

[`hypergeom.multi_continue`](hypergeom.multi_continue.md) · [`hypergeom.MultiGerm`](hypergeom.MultiGerm.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
