# EtaAlgebra

> `EtaAlgebra(u)`  
> the algebra of rational functions of u times η-functions of u + c, with canonical forms, products, shifts, derivatives and Σ.
>
> `EtaAlgebra(u, convention="C1")`  
> uses ETA-1's Σ convention (inverse of F(u) − F(u + i)).

*Module:* `wolfsymb`

## Details

- Elements are ordinary expressions; every method returns an expression in canonical form.
- Canonical form: each shift c is reduced to its class base point Re c + i·frac(Im c) by the shift relation; products within a class are linearised by the quasi-shuffle product; products across classes stay products; coefficients are rational functions in partial-fraction form (poles at Gaussian rational points).
- Conventions: `E.conventions` lists them. The default "QSCWeakCoupling" matches the prototype `QSCWeakCoupling2.m`.

## Definition

For integer indices $s_j \ne 0$ with twists $z_j = \operatorname{sign}(s_j)$,

$$\eta_{s_1,\ldots,s_k}(u) = \sum_{n_1 > n_2 > \cdots > n_k \ge 0} \prod_{j=1}^{k} \frac{z_j^{\,n_j}}{(u + i n_j)^{|s_j|}},\qquad \eta_{\varnothing}(u) = 1 .$$

The sum converges unless $s_1 = 1$. Words starting with $1$ are regularised by dropping $\log N$
from the truncated sums, so that $\eta_1(u) = i\,\psi(-iu)$, and words with leading ones are
polynomials in $\eta_1$ (quasi-shuffle). Shift relation, with $Z_w = \prod_j z_j$ and $w'$ the word
without its last letter:

$$\eta_w(u) = Z_w\,\eta_w(u+i) + Z_{w'}\,u^{-|s_k|}\,\eta_{w'}(u+i).$$

## Examples

### Basic examples

```python
E = EtaAlgebra(u)
E.canonical(eta(u + 2*I, 2))
```
```text
= eta(u, 2) - 1 / u^2 - 1 / (u + I)^2
```

```python
E.conventions['sigma']
```
```text
= Sigma[F](u + I) - Sigma[F](u) = F(u); Sigma[u^-s] = -eta(u, s); rational part without constant term at u = oo
```

### Scope

```python
E.canonical(eta(u + 3*I/2, 2) * eta(u, 3))
```
```text
= eta(u, 3) * eta(u + 1/2 * I, 2) - eta(u, 3) / (u + 1/2 * I)^2
```

```python
E.summary(eta(u, 2) * eta(u + I/2, 3) * eta(u, 1))
```
```text
= {'terms': 3, 'words': 3, 'max_weight': 3, 'max_depth': 2, 'shift_classes': ['0', '1/2 * I']}
```

### Options

```python
E1 = EtaAlgebra(u, convention='C1')
E1.conventions['sigma']
```
```text
= Sigma[F](u) - Sigma[F](u + I) = F(u); Sigma[u^-s] = eta(u, s); rational part without constant term at u = oo
```

```python
EtaAlgebra(u, step=I).conventions['sigma']
```
```text
= Sigma[F](u + I) - Sigma[F](u) = F(u); Sigma[u^-s] = -eta(u, s); rational part without constant term at u = oo
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `step` |  | `None` | Shift step of the lattice on which the eta functions are defined; only the imaginary unit I is implemented, so None (default) and I are accepted and anything else raises NotImplementedError. |
| `convention` | str | `'QSCWeakCoupling'` | Sign convention of the summation operator Sigma: 'QSCWeakCoupling' (default) solves `Sigma[F](u + I) - Sigma[F](u) = F(u)`, 'C1' solves `Sigma[F](u) - Sigma[F](u + I) = F(u)`; any other name raises NotImplementedError. |

## Algorithms and credits

- η-functions in weak-coupling QSC: C. Marboe, D. Volin, *Quantum spectral curve as a tool for a
  perturbative quantum field theory*, Nucl. Phys. B 899 (2015), [arXiv:1411.4758](https://arxiv.org/abs/1411.4758);
  N. Gromov, *Introduction to the spectrum of N = 4 SYM and the quantum spectral curve* (2017),
  [arXiv:1708.03648](https://arxiv.org/abs/1708.03648). Conventions follow the prototype package
  `QSCWeakCoupling2.m` (N. Gromov and collaborators).
- Quasi-shuffle algebra: M. E. Hoffman, *Quasi-shuffle products*, J. Algebraic Combin. 11 (2000),
  [arXiv:math/9907173](https://arxiv.org/abs/math/9907173).
- Nested-sum algorithms: S. Moch, P. Uwer, S. Weinzierl, *Nested sums, expansion of transcendental
  functions and multi-scale multi-loop integrals*, J. Math. Phys. 43 (2002), [arXiv:hep-ph/0110083](https://arxiv.org/abs/hep-ph/0110083).

## Related functions

[`eta`](eta.md) · [`EtaAlgebra.canonical`](EtaAlgebra.canonical.md) · [`EtaAlgebra.Sigma`](EtaAlgebra.Sigma.md) · [`EtaAlgebra.shift`](EtaAlgebra.shift.md) · [`EtaAlgebra.product`](EtaAlgebra.product.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
