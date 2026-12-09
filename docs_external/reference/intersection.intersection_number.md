# intersection.intersection_number

> `intersection_number(omega, phi_L, phi_R, z)`  
> ⟨φ_L|φ_R⟩ for the twist with d log u = ω dz; forms by their coefficient of dz.

*Module:* `wolfsymb.intersection`

## Details

- Σ over the poles p of ω and ∞ of Res_p(ψ_p φ_R) with ∇_ω ψ_p = φ_L solved as a Laurent series ((k + Res ω) c_k = f_(k−1) − Σ_j w_j c_(k−1−j)); normalisation of Mastrolia–Mizera (no 2πi); the right form lives in the dual cohomology (twist 1/u).
- Coefficients are rational functions of the parameters; poles must be rational in them (algebraic poles are refused), and the exponents at poles must not be integers (regulate them).

## Examples

### Basic examples

```python
intersection_number(w, 1/z, 1/z, z)
```
```text
= b / (a * (a + b))
```

```python
intersection_number(w, 1/z, 1/(z - 1), z)
```
```text
= -1 / (a + b)
```

```python
intersection_number(w, 1/z**2, 1/z, z)
```
```text
= b / (a * (a - 1))
```

## Algorithms and credits

- Intersection numbers of twisted cocycles: K. Cho, K. Matsumoto, *Intersection theory for twisted cohomologies and
  twisted Riemann's period relations I*, Nagoya Math. J. 139 (1995) 67; K. Matsumoto, Osaka J. Math. 35 (1998) 873.
- Feynman integrals: P. Mastrolia, S. Mizera, *Feynman integrals and intersection theory*,
  [arXiv:1810.03818](https://arxiv.org/abs/1810.03818) (normalisation used here, without 2πi);
  H. Frellesvig, F. Gasparotto, S. Laporta, M. K. Mandal, P. Mastrolia, L. Mattiazzi, S. Mizera,
  [arXiv:1901.11510](https://arxiv.org/abs/1901.11510), [arXiv:1907.02000](https://arxiv.org/abs/1907.02000),
  [arXiv:2008.04823](https://arxiv.org/abs/2008.04823); S. Weinzierl, [arXiv:2002.01930](https://arxiv.org/abs/2002.01930);
  G. Fontana, T. Peraro, [arXiv:2304.14336](https://arxiv.org/abs/2304.14336); G. Brunello, V. Chestnov, G. Crisanti,
  H. Frellesvig, M. K. Mandal, P. Mastrolia, [arXiv:2401.01897](https://arxiv.org/abs/2401.01897).
- Number of master integrals from critical points: R. N. Lee, A. A. Pomeransky,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676).

## Related functions

[`intersection.intersection_matrix`](intersection.intersection_matrix.md) · [`intersection.decompose`](intersection.decompose.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
