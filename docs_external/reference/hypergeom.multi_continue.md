# hypergeom.multi_continue

> `hypergeom.multi_continue(germ, path, digits=None)`  
> the germ continued along the exact polygon path (path[0] = germ.point); the value is recomputed along the whole path from the series point.

*Module:* `wolfsymb.hypergeom`

## Details

- Every segment is checked against the singular locus: a segment meeting it is refused (UnsupportedDomainError), never stepped through.
- Germs carry winding numbers around each component (the abelian class of the path); ``same_class`` compares them. Equal winding vectors are necessary, not sufficient, for homotopy.
- For the F1 arrangement ``germ.path_class()`` is the exact homotopy class of the path relative to the principal one (``.local``: certified principal sheet of F) and ``germ.same_sheet(other)`` decides whether two germs agree (hypergeom.sheets).

## Examples

### Basic examples

```python
up = multi_continue(H, [b, ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)
down = multi_continue(H, [b, ((1, R(-1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20)
up.value, down.value
```
```text
= (CBall([1.24190062899153644665553414924168844403346714 +/- 9.09e-45] + [0.44108676879766275479841788528318593553156646 +/- 9.09e-45]*I), CBall([1.24190062899153644665553414924168844403346714 +/- 9.09e-45] + [-0.44108676879766275479841788528318593553156646 +/- 9.09e-45]*I))
```

```python
up.winding['x - 1'], down.winding['x - 1'], up.same_class(down)
```
```text
= (-0.5, 0.5, False)
```

```python
up.path_class(), down.path_class(), up.same_sheet(down).verdict
```
```text
= (PathClass(x1^-1), PathClass(1 (trivial)), 'different')
```

### Options

```python
vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}
F = appell_f1()
multi_continue(F, [(R(1, 2), R(1, 4)), ((1, R(1, 2)), R(1, 4)), (R(3, 2), R(1, 4))], digits=20, values=vals).value
```
```text
= [1.24190062899153644665553414924168844403346714 +/- 9.09e-45] + [0.44108676879766275479841788528318593553156646 +/- 9.09e-45]*I
```

### Possible issues

```python
# raises: the segment crosses x = 1
multi_continue(H, [b, (R(3, 2), R(1, 4))])
```
```text
! UnsupportedDomainError: pfaffian: the path crosses the singular locus (segment 2); route it around the singular hypersurface or ask for a limit
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int \| None | `None` | correct digits at the end (default: the germ's digits) |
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

[`hypergeom.multi_eval`](hypergeom.multi_eval.md) · [`hypergeom.multi_monodromy`](hypergeom.multi_monodromy.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
