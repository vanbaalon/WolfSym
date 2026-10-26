# hypergeom.horn_series

> `hypergeom.horn_series(indices, variables, coefficient_ratio, base_coefficient=1)`  
> the Horn series Σ c_n z^n with c_0 = base_coefficient and c_{n+e_i}/c_n = coefficient_ratio[n_i].

*Module:* `wolfsymb.hypergeom`

## Details

- The denominator of the i-th ratio must contain (n_i + 1) (so c_n has 1/n_i!); otherwise the Horn operator would not annihilate the series and the call raises.
- Free symbols other than the indices are parameters; ``values`` (or ``with_values``) give them numbers for the numerics.
- Methods: ``annihilators``, ``groebner``, ``standard_monomials``, ``rank``, ``pfaffian``, ``in_convergence_region``, ``local_exponents``, ``resonant_locus``, ``rank_at``, ``series``, ``coefficient``, ``pochhammer``.

## Examples

### Basic examples

```python
m, n, x, y, a, b1, b2, c = symbols('m n x y a b1 b2 c')
H = horn_series([m, n], [x, y], {m: (a + m + n)*(b1 + m)/((c + m + n)*(m + 1)),
                                 n: (a + m + n)*(b2 + n)/((c + m + n)*(n + 1))})
H.rank
```
```text
= 3
```

```python
H.annihilators()[0]
```
```text
= ThetaOp((1 - x)*theta1^2 + (1 - x)*theta1*theta2 + (c - a * x - b1 * x - 1)*theta1 + (-b1 * x)*theta2 + (-a * b1 * x))
```

```python
H.series(2)
```
```text
= a * b1 * x / c + a * b2 * y / c + x^2 * (a^2 * b1^2 / 2 + a^2 * b1 / 2 + a * b1^2 / 2 + a * b1 / 2) / (c^2 + c) + x * y * (a^2 * b1 * b2 + a * b1 * b2) / (c^2 + c) + y^2 * (a^2 * b2^2 / 2 + a^2 * b2 / 2 + a * b2^2 / 2 + a * b2 / 2) / (c^2 + c) + 1
```

### Scope

```python
H.pfaffian().singular_locus()
```
```text
= [x, y, x - 1, x - y, y - 1]
```

```python
H.pochhammer()
```
```text
= ([(a, (1, 1)), (b1, (1, 0)), (b2, (0, 1))], [(c, (1, 1)), (1, (1, 0)), (1, (0, 1))], [1, 1])
```

### Options

```python
m, n, x, y, a, c = symbols('m n x y a c')
H = horn_series([m, n], [x, y], {m: (a + m + n)/((c + m + n)*(m + 1)), n: (a + m + n)/((c + m + n)*(n + 1))},
                base_coefficient=2, parameters=[a, c], name='Phi')
H, H.coefficient((0, 0)), H.rank
```
```text
= (Phi(ratios=['(a + m + n) / (c * m + m^2 + m * n + c + m + n)', '(a + m + n) / (c * n + m * n + n^2 + c + m + n)'], variables=['x', 'y']), 2, 2)
```

### Possible issues

```python
# raises: the ratio needs a factor (n + 1)
horn_series([m, n], [x, y], {m: (a + m)/(c + m), n: (a + n)/((c + n)*(n + 1))})
```
```text
! UnsupportedDomainError: horn_series: the denominator of ratio 1 must vanish at n_1 = -1 (a factor (n_1 + 1), i.e. c_n with 1/n_1!); multiply the ratio and rescale the variable
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base_coefficient` |  | `1` | c_0, the coefficient of z^0 (default 1) |
| `parameters` |  | `None` | the symbols that are parameters (default: every free symbol of the ratios other than the indices) |
| `name` |  | `''` | a display name |

## Errors

- `E_UNSUPPORTED_DOMAIN`: a ratio without the factor (n_i + 1), or the wrong number of ratios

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

[`hypergeom.appell_f1`](hypergeom.appell_f1.md) · [`hypergeom.horn_pfaffian_system`](hypergeom.horn_pfaffian_system.md) · [`hypergeom.multi_eval`](hypergeom.multi_eval.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
