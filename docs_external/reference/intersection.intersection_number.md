# intersection.intersection_number

> `intersection_number(omega, phi_L, phi_R, z)`  
> ⟨φ_L|φ_R⟩ for the twist with d log u = ω dz; forms by their coefficient of dz.

*Module:* `wolfsymb.intersection`

## Details

- Σ over the poles p of ω and ∞ of Res_p(ψ_p φ_R) with ∇_ω ψ_p = φ_L solved as a Laurent series ((k + Res ω) c_k = f_(k−1) − Σ_j w_j c_(k−1−j)); normalisation of Mastrolia–Mizera (no 2πi); the right form lives in the dual cohomology (twist 1/u).
- Coefficients are rational functions of the parameters, and the exponents at poles must not be integers (regulate them).
- Algebraic poles (the roots of an irreducible factor q(z) of degree > 1, e.g. z² − x) are summed without solving for the roots: the local computation runs once in the field K[α]/(q(α)) and the sum over the roots is the trace, from Newton's power sums. This is a global-residue treatment, as in Weinzierl and Fontana–Peraro.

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

### Scope

```python
# algebraic poles at ±sqrt(x): no square roots in the result
wq = twisted_dlog(z**a * (z**2 - x)**b, z)
intersection_number(wq, 1/(z**2 - x), 1/(z**2 - x), z), intersection_number(wq, 1/z, 1/z, z)
```
```text
= (1 / (2 * b * x), 2 * b / (a * (a + 2 * b)))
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

[`intersection.intersection_matrix`](intersection.intersection_matrix.md) · [`intersection.decompose`](intersection.decompose.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
