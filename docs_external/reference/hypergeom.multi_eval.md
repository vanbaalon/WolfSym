# hypergeom.multi_eval

> `hypergeom.multi_eval(H, point, digits=30)`  
> the certified value of the Horn function H at the exact point (principal sheet: radial continuation), as a HyperResult.
>
> `hypergeom.multi_eval(H, point, path=P)`  
> the value continued along the exact polygon P from the principal germ at P[0].

*Module:* `wolfsymb.hypergeom`

## Details

- Initial data from the multiple series at s·point (s = 2^−k chosen for the tail bound), then Pfaffian transport along the radial segment. ``result.germ`` is the MultiGerm, ``result.ball`` the exact ball, ``result.plan.explain()`` the steps.
- Points on a component through the origin (F1: x = 0, y = 0, x = y) are evaluated by the restricted system on that line, with the residue condition R·Y = 0 checked (it certifies that the germ being continued is the analytic one).
- Points are exact: Python ints, Fractions, (re, im) pairs, complex numbers with exact binary parts, or numeric Exprs.

## Examples

### Basic examples

```python
r = multi_eval(H, (R(1, 2), R(-1, 3)), digits=40)
r.value
```
```text
= 1.0611178301994538986169197603118921652836527166471707477683977024
```

```python
print(r.plan.explain())
```
```text
1. principal (radial) path from the origin
2. series at (1/8, -1/12): theta-vector over [(0, 0), (0, 1), (1, 0)] (certified tail bound)
3. transport along 1 segment(s): 4 Taylor steps, <= 243 terms, 238 bits, closest approach to the singular locus 0.125
precision: 40 digits requested (Arb escalates the working precision until the ball is that accurate)
```

### Scope

```python
multi_eval(H, ((R(3, 4)), (0, 1)), digits=30).value
```
```text
= 1.133670694214612482930659003271626832562063517989581223 + 0.0901052339300499410845952799858121165601897809467658584*I
```

```python
# on the axis y = 0 and outside |x| < 1: equals 2F1(a, b1; c; x)
multi_eval(H, (-3, 0), digits=30).value
```
```text
= 0.805588976082395598250398821897253773401774319116352476
```

```python
evaluate(hypergeometric2F1(R(1, 3), R(1, 2), R(5, 4), -3), backend='arb', digits=30)
```
```text
= 0.805588976082395598250398821897
```

### Options

```python
# path=: a non-principal sheet (passing below x = 1 to x = 3/2)
multi_eval(H, None, path=[(R(1, 2), R(1, 4)), ((1, R(-1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20).value
```
```text
= 1.241900628991536446655534149241688444033467136 + -0.4410867687976627547984178852831859355315664616*I
```

```python
vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}
F = appell_f1()
multi_eval(F, (-2, R(-3, 2)), digits=20, values=vals).value
```
```text
= 0.7920592339556141547924107188101030954297
```

### Possible issues

```python
# raises BranchRequired: the radial path meets x = 1
multi_eval(H, (2, R(1, 4)))
```
```text
! BranchRequired: the radial path to (2, 1/4) meets the singular locus at s = 0.5 (the point is on a cut of the principal sheet): give an explicit path (multi_continue) that fixes the side
```

```python
# raises NoCertifiedMethod: the point is on x = 1
multi_eval(H, (1, R(1, 4)))
```
```text
= HyperResult(value=Ball(real='1.54514904944893055086094153037639723685837713291311629001278675549', imag='0.0', radius=6.39e-65, certified=True), trust='numerically_enclosed', digits=30, method='')
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `values` |  | `None` | The certified value F(point) as a HyperResult (principal sheet, or along ``path`` from the principal germ at path[0]; ``point`` is then ignored); ``result.germ`` is the MultiGerm, ``result.ball`` its exact CBall. ``values`` gives parameter values (a dict {name or symbol: number}) that override those stored in H. |
| `path` |  | `None` | The certified value F(point) as a HyperResult (principal sheet, or along ``path`` from the principal germ at path[0]; ``point`` is then ignored); ``result.germ`` is the MultiGerm, ``result.ball`` its exact CBall. ``values`` gives parameter values (a dict {name or symbol: number}) that override those stored in H. |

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

[`hypergeom.multi_continue`](hypergeom.multi_continue.md) · [`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md) · [`hyper_eval`](hyper_eval.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
