# ibp.Family

> `Family(loop, external, propagators, kinematics)`  
> an integral family I(a) = ∫ Π d^d k / Π D_b^(a_b): loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators (irreducible numerators included) and the values {(p_i, p_j): number} of all external scalar products.

*Module:* `wolfsymb.ibp`

## Details

- Propagators are taken literally (D = q² − m² or q² + m²); the IBP identities do not depend on the signature, but the normalisation of the results does.
- Kinematic invariants and masses are rational numbers or linear forms in symbols (s/2, −(s + t)/2, msq: use a symbol for m²); results are exact rational functions of d and the symbols.
- With symbols, the coefficients are reconstructed along random lines v = t z + s (Thiele in t, dense interpolation of the homogeneous t-coefficients, CRT), as in FiniteFlow and FireFly.

## Examples

### Basic examples

```python
bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})
bubble.reduce([(1, 2)]).rules()
```
```text
= {(1, 2): {(1, 1): -(d - 3) / 3}}
```

### Scope

```python
from wolfsymb import symbol
s = symbol('s')
Family([k], [p], [k**2, (k + p)**2], {(p, p): s}).reduce([(2, 2)]).rules()
```
```text
= {(2, 2): {(1, 1): (d - 6) * (d - 3) / s^2}}
```

## Algorithms and credits

- Integration by parts: K. G. Chetyrkin, F. V. Tkachov, *Integration by parts: the algorithm to calculate
  β-functions in 4 loops*, Nucl. Phys. B 192 (1981) 159; F. V. Tkachov, Phys. Lett. B 100 (1981) 65.
- Laporta's algorithm: S. Laporta, *High-precision calculation of multiloop Feynman integrals by difference
  equations*, Int. J. Mod. Phys. A 15 (2000) 5087, [hep-ph/0102033](https://arxiv.org/abs/hep-ph/0102033).
- Finite fields and functional reconstruction: A. von Manteuffel, R. M. Schabinger,
  [arXiv:1406.4513](https://arxiv.org/abs/1406.4513); T. Peraro, [arXiv:1608.01902](https://arxiv.org/abs/1608.01902)
  and *FiniteFlow*, [arXiv:1905.08019](https://arxiv.org/abs/1905.08019); J. Klappert, F. Lange, *FireFly*,
  [arXiv:1904.00009](https://arxiv.org/abs/1904.00009), [arXiv:2004.01463](https://arxiv.org/abs/2004.01463).
- Equation selection by a numeric probe, as in *Kira*: P. Maierhöfer, J. Usovitsch, P. Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610); J. Klappert, F. Lange, P. Maierhöfer, J. Usovitsch,
  [arXiv:2008.06494](https://arxiv.org/abs/2008.06494); F. Lange, J. Usovitsch, Z. Wu (Kira 3),
  [arXiv:2505.20197](https://arxiv.org/abs/2505.20197).
- Zero sectors: R. N. Lee, A. A. Pomeransky, *Critical points and number of master integrals*,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676); R. N. Lee, *LiteRed*, [arXiv:1212.2685](https://arxiv.org/abs/1212.2685),
  [arXiv:1310.1145](https://arxiv.org/abs/1310.1145).
- Sector symmetries from the Symanzik polynomials: A. Pak, [arXiv:1111.0868](https://arxiv.org/abs/1111.0868); loop-momentum
  maps for integrals with numerators as in *LiteRed* (Lee, arXiv:1212.2685) and *Kira* (Maierhöfer, Usovitsch, Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610)).
- IBP relations without doubled propagators from syzygies: J. Gluza, K. Kajda, D. A. Kosower,
  [arXiv:1009.0472](https://arxiv.org/abs/1009.0472); R. M. Schabinger, [arXiv:1111.4220](https://arxiv.org/abs/1111.4220)
  (linear-algebra ansatz); H. Ita, [arXiv:1510.05626](https://arxiv.org/abs/1510.05626); K. J. Larsen, Y. Zhang,
  [arXiv:1511.01071](https://arxiv.org/abs/1511.01071); *NeatIBP*, Z. Wu, J. Boehm, R. Ma, H. Xu, Y. Zhang,
  [arXiv:2305.08783](https://arxiv.org/abs/2305.08783); Baikov representation: P. A. Baikov,
  [hep-ph/9603267](https://arxiv.org/abs/hep-ph/9603267).
- Related public reducers: FIRE (A. V. Smirnov, F. S. Chuharev, M. Zeng, [arXiv:1901.07808](https://arxiv.org/abs/1901.07808),
  [arXiv:2311.02370](https://arxiv.org/abs/2311.02370)), Reduze 2 (A. von Manteuffel, C. Studerus,
  [arXiv:1201.4330](https://arxiv.org/abs/1201.4330)), NeatIBP ([arXiv:2305.08783](https://arxiv.org/abs/2305.08783)),
  Blade ([arXiv:2405.14621](https://arxiv.org/abs/2405.14621)).

## Related functions

[`ibp.Family.reduce`](ibp.Family.reduce.md)

## Guides

[Multiloop Feynman integrals](guide-multiloop.md)
