# intersection.decompose_2

> `decompose_2(u, phi, left, right, z1, z2, inner_left, inner_right)`  
> the coefficients c with φ = Σ c_i e_i for two-variable master forms e (left) and h (right).

*Module:* `wolfsymb.intersection`

## Details

- c = ⟨φ|h⟩ C⁻¹, with every intersection number computed by intersection_number_2.

## Examples

### Basic examples

```python
v = z1**a*(1 - z1)**b*z2**c*(1 - z2)**d*(z2 - z1)**e
decompose_2(v, 2/(z1*z2) - 3/(z1*(z2 - 1)), [1/(z1*z2), 1/(z1*(z2 - 1))], [1/(z1*z2), 1/((z1 - 1)*(z2 - z1))], z1, z2, [1/z2, 1/(z2 - 1)], [1/z2, 1/(z2 - 1)])
```
```text
= [2, -3]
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

[`intersection.intersection_number_2`](intersection.intersection_number_2.md) · [`intersection.decompose`](intersection.decompose.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
