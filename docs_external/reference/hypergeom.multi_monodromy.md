# hypergeom.multi_monodromy

> `hypergeom.multi_monodromy(H, loop, digits=30)`  
> the transport matrix M of the closed exact polygon loop (Y(end) = M Y(start)), its winding numbers, and F before and after the loop.

*Module:* `wolfsymb.hypergeom`

## Details

- det M = exp(2πi Σ local exponents along the encircled component); for F1 around x = 1 the eigenvalues are 1, 1, exp(2πi(c − a − b1)) and M − I has rank one.

## Examples

### Basic examples

```python
m = multi_monodromy(H, multi_loop((R(1, 2), R(1, 4)), 0, 1), digits=20)
m.winding
```
```text
= {'x': 8.834874115176436e-18, 'y': 0.0, 'x - 1': 1.0000000000000002, 'x - y': 3.533949646070574e-17, 'y - 1': 0.0}
```

```python
m.before, m.after
```
```text
= (CBall([1.11407366825024004212124460508318882105992879 +/- 2.76e-45] + [+/- 2.76e-45]*I), CBall([2.687916563978877009278730850400710356683 +/- 7.04e-40] + [-0.421709932923947935380310005428071516206 +/- 7.04e-40]*I))
```

```python
import cmath
cmath.exp(2j*cmath.pi*(5/4 - 1/3 - 1/2))
```
```text
= (-0.8660254037844389+0.49999999999999956j)
```

### Options

```python
vals = {'a': R(1, 3), 'b1': R(1, 2), 'b2': R(2, 7), 'c': R(5, 4)}
F = appell_f1()
lp = multi_loop((R(1, 2), R(1, 4)), 0, 1)
g0 = multi_germ(F, lp[0], digits=20, values=vals)
multi_monodromy(F, lp, digits=20, values=vals, germ=g0).after
```
```text
= [2.687916563978877009278730850400710356683 +/- 7.04e-40] + [-0.421709932923947935380310005428071516206 +/- 7.04e-40]*I
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `digits` | int | `30` | correct significant digits of numerical results |
| `values` |  | `None` | parameter values {name or symbol: number} that override those stored in H (symbolic parameters must get values for the numerics) |
| `germ` | MultiGerm \| None | `None` | the germ at the base point to carry around the loop (default: the principal germ there), for `before` and `after` |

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

[`hypergeom.multi_loop`](hypergeom.multi_loop.md) · [`hypergeom.multi_transport`](hypergeom.multi_transport.md)

## Guides

[Multivariate hypergeometric functions (Appell, Lauricella, Horn)](guide-hypergeometric-multivariate.md)
