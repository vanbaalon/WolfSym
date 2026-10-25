# EtaAlgebra.large_u

> `E.large_u(f, order=n)`  
> the asymptotic series of f at u → ∞ through u^(−n).

*Module:* `wolfsymb`

## Details

- η-words are expanded with exact coefficients from the Euler–Maclaurin operator (Boole's formula for total twist −1), cached per word; products and rational coefficients go through the lazy series engine.
- Divergent words bring log u (η₁ ~ i log u + π/2 + …).

## Definition

$\Sigma[f] = -\Big[(i\partial)^{-1} f - \tfrac12 f + \sum_{k\ge1} \frac{B_{2k}}{(2k)!}(i\partial)^{2k-1} f\Big]$ on series in $1/u$ (C1 orientation).

## Examples

### Basic examples

```python
E.large_u(eta(u, 2), order=5)
```
```text
= -I / u + 1 / (2 * u^2) + 1/6 * I / u^3 + 1/30 * I / u^5 + O(1 / u^6)
```

```python
E.large_u(eta(u, 2, 1), order=6)
```
```text
= -1 / u + -1/4 * I / u^2 - 1 / (36 * u^3) + -1/24 * I / u^4 - 7 / (450 * u^5) + -1/40 * I / u^6 + O(1 / u^7)
```

### Scope

```python
E.large_u(eta(u, -1), order=4)
```
```text
= 1 / (2 * u) + 1/4 * I / u^2 + 1/8 * I / u^4 + O(1 / u^5)
```

```python
E.large_u(eta(u, 1, 2), order=3)
```
```text
= (log(u) - 1/2 * I * pi + 1) / u + (pi / 4 + 1/2 * I * log(u) + 1/4 * I) / u^2 + (1/12 * I * pi - log(u) / 6 - 5/36) / u^3 + O(1 / u^4)
```

```python
E.large_u(eta(u, 2) * eta(u + I/2, 2) / (u + 1), order=6)
```
```text
= -1 / u^3 + (1 - 1/2 * I) / u^4 + (-11/12 + 1/2 * I) / u^5 + (11/12 - 13/24 * I) / u^6 + O(1 / u^7)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `order` |  | `10` | the monomial order ("lex", "grevlex", ...) or the series order, as in the forms above |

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

[`series`](series.md) · [`EtaAlgebra.small_u`](EtaAlgebra.small_u.md) · [`eta`](eta.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
