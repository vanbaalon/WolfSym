# eta

> `eta(u, s1, ..., sk)`  
> the η-function η_{s1,…,sk}(u); a negative index is a twisted (alternating) slot.
>
> `eta(u)`  
> is 1.

*Module:* `wolfsymb`

## Details

- `eta` builds an expression; it is not evaluated symbolically except for exact L0 rules: `eta(u)` = 1 and `eta(I, w)` = I^(−|w|) ζ_w (with the product of the twists).
- The argument can be any expression; the η-algebra (`EtaAlgebra`) requires the variable plus a Gaussian rational shift.
- `diff` uses ∂η_w = −Σⱼ |sⱼ| η_{w+eⱼ} (the twist is kept).
- `series` expands η at u → ∞ (exact Euler–Maclaurin / Boole coefficients, cached per word), at the poles u = −i n (shift relation first) and elsewhere by Taylor coefficients (MZVs at u = i m).
- `evaluate(..., backend="arb")`: depth 1 through the Hurwitz zeta function (rigorous); deeper words by shifting to a large argument and summing the asymptotic series (the tail is estimated: `certified` is False).
- In Mathematica syntax the head is `eta[u, s1, ..., sk]`; in the prototype it is `η[{z..},{s..}][u]`.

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
eta(u, 2, 1)
```
```text
= eta(u, 2, 1)
```

```python
eta(I, 3, 2)
```
```text
= -I * zeta(3, 2)
```

```python
diff(eta(u, 2, 1), u)
```
```text
= -eta(u, 2, 2) - 2 * eta(u, 3, 1)
```

```python
evaluate(eta(Fraction(1, 3) + I/5, 2, 1), backend='arb', digits=20)
```
```text
= -3.2971176334229868163 + 1.3980972887190811787*I
```

### Scope

A negative index is a twist -1 in that slot (alternating sums):


```python
eta(I, -1)
```
```text
= I * mzv(-1)
```

```python
series(eta(u, 2), u, oo, 5)
```
```text
= -I / u + 1 / (2 * u^2) + 1/6 * I / u^3 + 1/30 * I / u^5 + O(1 / u^6)
```

```python
series(eta(u, 2), u, 0, 1)
```
```text
= 1 / u^2 - zeta(2) + -2 * I * u * zeta(3) + O(u^2)
```

Divergent words are polynomials in eta(u, 1) = I psi(-I u):


```python
series(eta(u, 1), u, oo, 3)
```
```text
= pi / 2 + I * log(u) + 1 / (2 * u) + 1/12 * I / u^2 + O(1 / u^4)
```

### Properties and relations

The shift relation holds identically:


```python
E.canonical(eta(u, 2, 1) - eta(u + I, 2, 1) - eta(u + I, 2)/u)
```
```text
= 0
```

The quasi-shuffle product:


```python
E.canonical(eta(u, 2) * eta(u, 3))
```
```text
= eta(u, 2, 3) + eta(u, 3, 2) + eta(u, 5)
```

### Possible issues

eta(u, 1, ...) has no value at u = I (the zeta value diverges); the expression stays unevaluated:


```python
eta(I, 1, 2)
```
```text
= eta(I, 1, 2)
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

## Related functions

[`EtaAlgebra`](EtaAlgebra.md) · [`zeta`](zeta.md) · [`mzv`](mzv.md) · [`eta.stuffle`](eta.stuffle.md) · [`EtaAlgebra.large_u`](EtaAlgebra.large_u.md)

## Guides

[η-functions, zeta values and polylogarithms](guide-eta-zeta.md)
