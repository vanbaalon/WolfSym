# hypergeom.HornSeries

> `hypergeom.HornSeries(indices, variables, ratios, base=1, parameters=None, name='', values=None)`  
> the Horn series object (see horn_series); holds the operators, Gröbner basis and Pfaffian system.

*Module:* `wolfsymb.hypergeom`

## Details

- ``rank_at(values)`` recomputes the Gröbner basis at a parameter point: None when the specialised Horn ideal is not holonomic (for F1 on c = a + 1, where the generic basis divided by a − c + 1). ``resonant_locus()`` lists the parameter divisors and the exponent differences that must avoid the integers (exponents from residues are defined modulo integers in the θ-basis).

## Examples

### Basic examples

```python
F = appell_f1()
rl = F.resonant_locus()
rl['groebner_divisor'], rl['conditions']
```
```text
= ([a - c + 1], [c - b2 - 1, c - b1 - 1, a + b1 - c + 1, b1 + b2, a + b2 - c + 1, a - b1 - b2])
```

```python
a, b1, b2, c = symbols('a b1 b2 c')
F.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: R(7, 4)}), F.rank_at({a: 1, b1: R(1, 2), b2: R(1, 3), c: 2})
```
```text
= (3, None)
```

### Options

```python
m, n, x, y, a, c = symbols('m n x y a c')
H = HornSeries((m, n), (x, y), [(a + m + n)/((c + m + n)*(m + 1)), (a + m + n)/((c + m + n)*(n + 1))],
               base=1, parameters=(a, c), name='Phi2', values={a: R(1, 3), c: R(5, 4)})
multi_eval(H, (R(1, 10), R(1, 20)), digits=20).value
```
```text
= 1.041843519919960265858352882318657462702071932323853422725404
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `base` |  | `1` |  |
| `parameters` |  | `None` | ``parameters``: symbols that are parameters (default: every free symbol of the ratios other than the indices); ``values``: optional {parameter: exact number} used by the numerics. |
| `name` |  | `''` | ``name`` is for display. |
| `values` |  | `None` | ``parameters``: symbols that are parameters (default: every free symbol of the ratios other than the indices); ``values``: optional {parameter: exact number} used by the numerics. |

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

[`hypergeom.horn_series`](hypergeom.horn_series.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
