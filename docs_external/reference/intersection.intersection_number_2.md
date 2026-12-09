# intersection.intersection_number_2

> `intersection_number_2(u, phi_L, phi_R, z1, z2, inner_left, inner_right)`  
> ⟨φ_L|φ_R⟩ of two-variable forms (coefficients of dz1 ∧ dz2) for the twist u, by recursive fibration.

*Module:* `wolfsymb.intersection`

## Details

- Inner layer: bases e_i (left) and h_j (right) of the z2-cohomology with z1 a parameter, C = ⟨e|h⟩ and the connection Ω in z1. Then φ_L = Σ φ_i e_i, v_j = ⟨e_j|φ_R⟩, and ⟨φ_L|φ_R⟩ = Σ_p Res_(z1 = p) ψ·v, where ∂ψ + ψ Ω = φ is solved as a Laurent series at every pole of Ω, φ and v, and at ∞.
- Ω may have higher-order poles when the leading matrix is invertible. Outer poles must be rational in the parameters; algebraic poles are handled in the inner variable.
- The result does not depend on the inner bases or on the order of fibration; the tests check both.

## Examples

### Basic examples

```python
# a product twist: the numbers factorise
intersection_number_2(z1**a*(1 - z1)**b*z2**c*(1 - z2)**d, 1/(z1*z2), 1/(z1*z2), z1, z2, [1/z2], [1/z2])
```
```text
= b * d / (a * c * (a + b) * (c + d))
```

### Scope

```python
v = z1**a*(1 - z1)**b*z2**c*(1 - z2)**d*(z2 - z1)**e
intersection_number_2(v, 1/(z1*z2), 1/(z1*z2), z1, z2, [1/z2, 1/(z2 - 1)], [1/z2, 1/(z2 - 1)])
```
```text
= (a^2 * b * d + a^2 * b * e + a * b^2 * d + a * b^2 * e + 2 * a * b * c * d + a * b * d^2 + 2 * a * b * d * e + a * b * e^2 + b^2 * c * d + b * c^2 * d + b * c * d^2 + 2 * b * c * d * e + c^2 * d * e + c * d^2 * e + c * d * e^2) / (a * c * (a + b + c + d + e) * (a + b + e) * (a + c + e) * (c + d + e))
```

## Algorithms and credits

- Intersection numbers of twisted cocycles: K. Cho, K. Matsumoto, *Intersection theory for twisted cohomologies and
  twisted Riemann's period relations I*, Nagoya Math. J. 139 (1995) 67; K. Matsumoto, Osaka J. Math. 35 (1998) 873.
- Feynman integrals: P. Mastrolia, S. Mizera, *Feynman integrals and intersection theory*,
  [arXiv:1810.03818](https://arxiv.org/abs/1810.03818) (normalisation used here, without 2πi);
  H. Frellesvig, F. Gasparotto, S. Laporta, M. K. Mandal, P. Mastrolia, L. Mattiazzi, S. Mizera,
  [arXiv:1901.11510](https://arxiv.org/abs/1901.11510), [arXiv:1907.02000](https://arxiv.org/abs/1907.02000),
  [arXiv:2008.04823](https://arxiv.org/abs/2008.04823); recursive (fibration) intersection numbers: S. Mizera,
  [arXiv:1711.00469](https://arxiv.org/abs/1711.00469), Frellesvig et al.
  [arXiv:1910.11852](https://arxiv.org/abs/1910.11852); S. Weinzierl, [arXiv:2002.01930](https://arxiv.org/abs/2002.01930);
  G. Fontana, T. Peraro, [arXiv:2304.14336](https://arxiv.org/abs/2304.14336); G. Brunello, V. Chestnov, G. Crisanti,
  H. Frellesvig, M. K. Mandal, P. Mastrolia, [arXiv:2401.01897](https://arxiv.org/abs/2401.01897).
- Number of master integrals from critical points: R. N. Lee, A. A. Pomeransky,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676).

## Related functions

[`intersection.intersection_number`](intersection.intersection_number.md) · [`intersection.decompose_2`](intersection.decompose_2.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
