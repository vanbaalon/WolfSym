# hypergeom.hyper_epsilon_expand

> `hypergeom.hyper_epsilon_expand(F, eps, order)`  
> the Laurent expansion in eps of pFq with parameters a_i0 + α_i eps, b_j0 + β_j eps: HPL coefficients (MZVs at z = 1) for integer base points; at half-integer base points HPLs/MPLs of an algebraic cover (u = (1 − √(1−z))/(1 + √(1−z)), u = √z or u = 2z − 2√(z² − z): letters {0, ±1} or {0, 1, 2}) where the family is polylogarithmic; else a holonomic answer with certified numerics (also beyond |z| < 1).

*Module:* `wolfsymb.hypergeom`

## Details

- Trust: symbolically_certified when the eps-hierarchy identity is proved (numeric directions, or symbolic ones on a sufficient grid), numerically_crosschecked otherwise, holonomic without closed forms.
- `evaluate(z)` gives certified coefficients (Arb power series in eps); `check(z, digits)` compares.

## Examples

### Basic examples

```python
hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, z), e, 3).coefficients
```
```text
= {0: 1, 1: -log(1 - z), 2: -hpl(z, 0, 1), 3: hpl(z, 0, 0, 1)}
```

```python
hyper_epsilon_expand(hypergeometric2F1(a*e, b*e, 1 + c*e, z), e, 3).coefficients[3]
```
```text
= a^2 * b * hpl(z, 0, 1, 1) + a * b^2 * hpl(z, 0, 1, 1) + a * b * c * (-hpl(z, 0, 0, 1) - hpl(z, 0, 1, 1))
```

### Scope

```python
hyper_epsilon_expand(hypergeometricPFQ([e, e, e], [1, 1], 1), e, 4).coefficients
```
```text
= {0: 1, 1: 0, 2: 0, 3: zeta(3), 4: pi^4 / 120}
```

```python
hyper_epsilon_expand(hypergeometric2F1(1, 1 + e, e, z), e, 1).coefficients
```
```text
= {-1: 1 / (1 - z)^2 - 1 / (1 - z), 0: 1 / (1 - z), 1: 0}
```

```python
# a half-integer family: coefficients in u = 2z - 2 sqrt(z^2 - z)
hyper_epsilon_expand(hypergeometric2F1(a*e, b*e, r(1, 2) + c*e, z), e, 2).u_coefficients
```
```text
= {0: 1, 1: 0, 2: -a * b * hpl(u, 1, 1)}
```

### Options

```python
x = symbol('x')
E = hyper_epsilon_expand(hypergeometric2F1(1, e, 1 + e, x), e, 2, variable=x, max_weight=3, certify=False)
E.trust, E.coefficients[2]
```
```text
= ('numerically_crosschecked', -hpl(x, 0, 1))
```

### Possible issues

```python
# the elliptic family stays holonomic (certified numerics only)
E = hyper_epsilon_expand(hypergeometric2F1(r(1, 2), r(1, 2), 1 + e, z), e, 1)
E.trust, E.evaluate(r(1, 4), digits=15)[0]
```
```text
= ('holonomic', CBall([1.0731820071493643750528417 +/- 4.53e-26]))
```

### Scripts

```ws
hyperEpsilonExpand(hypergeometric2F1(1, e, 1 + e, z), e, 2)
```
```text
1 - e^2 * hpl(z, 0, 1) - e * log(1 - z)
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `variable` |  | `None` | the variable of the coefficients (default: the head's symbolic argument) |
| `max_weight` | int \| None | `None` | the largest HPL weight tried in the ansatz of each coefficient (default: k - v + q + 2 for the coefficient of eps^k, v the leading order of the expansion) |
| `digits` | int | `30` | correct significant digits of numerical results |
| `certify` | bool | `True` | True (default) proves the coefficients by the eps-hierarchy of the hypergeometric operator; False skips the proof (trust numerically_crosschecked) |

## Algorithms and credits

- S. Moch, P. Uwer and S. Weinzierl, "Nested sums, expansion of transcendental functions and multiscale multiloop
  integrals", J. Math. Phys. 43 (2002) 3363 (integer-shifted parameters give multiple polylogarithms).
- T. Huber and D. Maître, "HypExp", Comput. Phys. Commun. 175 (2006) 122; 178 (2008) 755; M. Yu. Kalmykov, B. A.
  Kniehl et al. (MultiHypExp, differential reduction).
- E. Remiddi and J. Vermaseren, "Harmonic polylogarithms", Int. J. Mod. Phys. A15 (2000) 725.
- Method: exact Laurent coefficients of the series terms in eps; an ansatz Σ r(z) H(w; z) (letters 0, 1, words
  not ending in 0, r ∈ {z^m, (1 − z)^(−j)}) solved exactly (modular elimination + rational reconstruction,
  verified on every equation); certification by the eps-hierarchy of the hypergeometric operator (exact
  rational-function identities per HPL word) plus the initial data; at z = 1 the regularized HPL values (MZVs).
- Parameter derivatives: Arb power series in the parameters (polarization for mixed orders); outside |z| < 1 the
  path transport of R_k = R_(k−1)(shifted)[θ − 1] ∘ L.

## Related functions

[`hypergeom.hyper_parameter_derivative`](hypergeom.hyper_parameter_derivative.md) · [`zeta_reduce`](zeta_reduce.md) · [`hpl`](hpl.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
