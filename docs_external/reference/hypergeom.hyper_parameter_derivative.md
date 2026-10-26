# hypergeom.hyper_parameter_derivative

> `hypergeom.hyper_parameter_derivative(F, wrt, order=1)`  
> ∂^order F/∂(parameter)^order as the derivative node hypergeometricPFQDerivative (fixed heads: their derivative heads); `diff(F, a)` gives the same node.
>
> `hypergeom.pfq_parameter_derivative(a, b, z, wrt, order)`  
> a certified value, also outside the disk of convergence (path transport).
>
> `hypergeom.pfq_mixed_derivative(a, b, z, mu, nu, kz=0)`  
> a certified mixed derivative ∂^μ/∂a^μ ∂^ν/∂b^ν (∂/∂z)^kz of q+1Fq at |z| ≥ 1/2 (kz < p).
>
> `hypergeom.pfq_directional_series(a, b, z, direction, order)`  
> the certified Taylor coefficients [t^k] pFq(a + v_a t; b + v_b t; z), k ≤ order, of q+1Fq at |z| ≥ 1/2 (the eps-expansion numerics beyond the disk).
>
> `hypergeom.hyper_parameter_series(F, eps, order, z=z0)`  
> (valuation, [ball, ...]): certified eps-coefficients of F with parameters linear in eps, at a numerical z0 (also |z0| ≥ 1).

*Module:* `wolfsymb.hypergeom`

## Details

- Mathematica: Derivative[{m..}, {n..}, 0][HypergeometricPFQ][{a..}, {b..}, z].
- Arb power series in the parameters inside |z| < 1 (q+1Fq) or everywhere (p ≤ q); outside, the annihilator R_k of the k-th derivative is transported along the principal path (one parameter), or for mixed orders and directional derivatives the block system of all Taylor coefficients G_β = [t^β] F(x0 + V t), β ≤ α: Σ_(γ ≤ β) L_γ G_(β−γ) = 0, a first-order system of rank (q + 1) Π(α_l + 1) with initial data inside the disk (Arb) and certified Pfaffian transport (hypergeom.pderiv). `hyper_eval` plans mixed derivative nodes at |z| ≥ 1 through it (method parameter_derivative); `hyper_parameter_series` uses the directional system at |z| ≥ 1.
- Checked against Mathematica's Derivative[...][HypergeometricPFQ] at z = 2, −3, 3 (the cut, from below) and a 4F3 at −5 to 33–35 digits, and against Arb's polarization inside the disk.
- `hyper_parameter_series(F, eps, order, z=z0)`: certified Laurent coefficients eps^v..eps^order of F(a0 + α eps; b0 + β eps; z0) as (v, [balls]) - Arb inside the disk, the directional system beyond it.

## Examples

### Basic examples

```python
D = diff(hypergeometricPFQ([a, b, c], [2, 3], z), c)
to_mathematica(D)
```
```text
= Derivative[{0, 0, 1}, {0, 0}, 0][HypergeometricPFQ][{a, b, c}, {2, 3}, z]
```

```python
evaluate(substitute(D, {a: r(1, 3), b: r(1, 2), c: r(2, 3), z: r(1, 2)}), backend='arb', digits=20)
```
```text
= 0.015499385992081111320
```

### Scope

```python
pfq_parameter_derivative([r(1, 3), r(1, 2), r(1, 5)], [r(3, 2), r(7, 4)], r(3, 2), ('a', 0), digits=20)
```
```text
= [0.09825658210115265983351216831762707102075094657003725546746532 +/- 5.28e-62] + [-0.0270075410959935403852381715027138965505150326560663175415368 +/- 5.28e-62]*I
```

```python
# mixed orders beyond the disk: d^2 F / da1 db1 of 3F2 at z = 2
pfq_mixed_derivative([r(1, 3), r(1, 2), r(1, 4)], [r(3, 2), r(7, 4)], 2, [1, 0, 0], [1, 0], digits=20)
```
```text
= [-0.08050937615590483646520243671438687 +/- 8.67e-36] + [0.12562871592103896823761639360662687 +/- 9.74e-36]*I
```

```python
# through the planner
D2 = substitute(diff(diff(hypergeometricPFQ([a, b, r(1, 4)], [r(3, 2), r(7, 4)], 2), a), b), {a: r(1, 3), b: r(1, 2)})
hyper_eval(D2, digits=20).method
```
```text
= parameter_derivative
```

```python
# eps-coefficients beyond the disk: F(1/3 + t, 1/2 + 2t, 1/4; 3/2 - t, 7/4; -3)
pfq_directional_series([r(1, 3), r(1, 2), r(1, 4)], [r(3, 2), r(7, 4)], -3, [1, 2, 0, -1, 0], 2, digits=15)
```
```text
= [CBall([0.96647648201599692492259292095415503999612 +/- 8.51e-41] + [+/- 2.25e-45]*I), CBall([-0.2323609974335593236204505435821824096905 +/- 3.02e-41] + [+/- 6.04e-44]*I), CBall([-0.3811554948321785488994341390251137724919 +/- 9.62e-41] + [+/- 8.60e-43]*I)]
```

```python
hyper_parameter_series(hypergeometricPFQ([r(1, 3) + e, r(1, 2), r(1, 4)], [r(3, 2), r(7, 4)], z), e, 2, z=-3, digits=15)
```
```text
= (0, [CBall([0.96647648201599692492259292095415503999612 +/- 8.51e-41] + [+/- 1.45e-45]*I), CBall([-0.09297239283615586122060886126335268049554 +/- 1.23e-41] + [+/- 1.82e-44]*I), CBall([0.0211296463040402670253353208763377593116 +/- 5.21e-42] + [+/- 1.29e-43]*I)])
```

### Options

```python
# kz: a z-derivative (below the order of the equation) on top of the parameter derivative
pfq_mixed_derivative([r(1, 3), r(1, 2), r(1, 4)], [r(3, 2), r(7, 4)], 2, [1, 0, 0], [0, 0], digits=15, kz=1)
```
```text
= [0.024981623871469628279519203682806 +/- 1.25e-33] + [-0.10809129744222366504720847657032 +/- 1.03e-32]*I
```

## Errors

- `E_NO_CERTIFIED_METHOD`: evaluate of a q+1Fq derivative node at |z| ≥ 1 (plain evaluate; use hyper_eval or pfq_mixed_derivative)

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

[`hypergeom.hyper_epsilon_expand`](hypergeom.hyper_epsilon_expand.md)

## Guides

[Hypergeometric shifts, poles and limits](guide-hypergeometric-symbolic.md)
