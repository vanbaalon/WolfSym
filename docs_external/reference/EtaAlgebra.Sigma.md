# EtaAlgebra.Sigma

> `E.Sigma(f)`  
> Σ[F], the inverse of the difference operator: `Σ[F](u + i) − Σ[F](u) = F(u)` (default convention).
>
> `EtaAlgebra(u, convention="C1").Sigma(f)`  
> inverts F(u) − F(u + i) instead.

*Module:* `wolfsymb`

## Details

- Closed form: Bernoulli polynomials for polynomial parts (Euler polynomials when the total twist is −1), new η-words for poles, summation by parts for polynomial × η.
- Zero-mode: the purely rational part of the result has no constant term at u = ∞, so the result does not depend on how the input is written.
- Poles must lie on the lattice of the word's shift class; products of words from different classes are not summed.

## Definition

With the default convention, $\Sigma[F]\,(u+i) - \Sigma[F]\,(u) = F(u)$; e.g. $\Sigma[u^{-s}] = -\eta_s(u)$ and $\Sigma[u^{-t}\eta_w(u+i)] = -Z_w\,\eta_{w,(t,Z_w)}(u)$.

## Examples

### Basic examples

```python
E.Sigma(1/u**2)
```
```text
= -eta(u, 2)
```

```python
E.Sigma(u**2)
```
```text
= -(1/3 * I * u^3 + u^2 / 2 - 1/6 * I * u)
```

```python
E.Sigma(eta(u + I, 2)/u**3)
```
```text
= -eta(u, 2, 3)
```

### Scope

```python
E.Sigma(u * eta(u, 2))
```
```text
= -(eta(u, 2) * (1/2 * I * u^2 + u / 2) + u / 2 + eta(u, 1) / 2)
```

```python
E.Sigma(eta(u, -2)/u**2)
```
```text
= -(eta(u, -2, -2) + eta(u, 4))
```

```python
E.Sigma(eta(u, 2)/(u + 2*I))
```
```text
= -(eta(u, 2) * (-1 / u - 1 / (u + I) - 3/2 * I) + eta(u, 2, 1) + eta(u, 3) + 5 / (4 * u) + 1 / (4 * (u + I)))
```

### Properties and relations

```python
F = u**3 * eta(u, 3, 2)
S = E.Sigma(F)
E.canonical(E.shift(S, I) - S - F)
```
```text
= 0
```

### Possible issues

```python
# raises: products of words at different shift classes are not summed
E.Sigma(eta(u, 2) * eta(u + I/2, 2))
```
```text
! UnsupportedDomainError: Sigma: products of eta functions at different shift classes
```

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

- Summation by parts and the twisted zero-mode follow the prototype `QSCWeakCoupling2.m`; results are checked against it on random inputs (tests/differential/eta_proto).

## Related functions

[`EtaAlgebra`](EtaAlgebra.md) · [`EtaAlgebra.shift`](EtaAlgebra.shift.md) · [`eta`](eta.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
