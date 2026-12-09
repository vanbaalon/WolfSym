# intersection.intersection_matrix

> `intersection_matrix(omega, left, right, z)`  
> the matrix C_ij = ⟨e_i|h_j⟩.

*Module:* `wolfsymb.intersection`

## Examples

### Basic examples

```python
D, s, r = symbols('D s r')
W = (D - 5)*z*(2*z**2 - s**2 - r**2)/((z**2 - s**2)*(z**2 - r**2))
phi = [1/(z + r) - 1/(z + s), 1/(z + s) - 1/(z - s), 1/(z - s) - 1/(z - r)]
# Mastrolia–Mizera: 2/(D - 5) [[2,-1,0],[-1,2,-1],[0,-1,2]]
intersection_matrix(W, phi, phi, z)
```
```text
= [[4 / (D - 5), -2 / (D - 5), 0], [-2 / (D - 5), 4 / (D - 5), -2 / (D - 5)], [0, -2 / (D - 5), 4 / (D - 5)]]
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

[`intersection.intersection_number`](intersection.intersection_number.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
