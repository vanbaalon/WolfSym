# hypergeom.hyper_parameter_derivative

> `hypergeom.hyper_parameter_derivative(F, wrt, order=1)`  
> ∂^order F/∂(parameter)^order as the derivative node hypergeometricPFQDerivative (fixed heads: their derivative heads); `diff(F, a)` gives the same node.
>
> `hypergeom.pfq_parameter_derivative(a, b, z, wrt, order)`  
> a certified value, also outside the disk of convergence (path transport).

*Module:* `wolfsymb.hypergeom`

## Details

- Mathematica: Derivative[{m..}, {n..}, 0][HypergeometricPFQ][{a..}, {b..}, z].
- Arb power series in the parameters inside |z| < 1 (q+1Fq) or everywhere (p ≤ q); outside, the annihilator R_k of the k-th derivative is transported along the principal path.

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
= [0.09825658210115265983351216831762707102075094657003725546746532 +/- 5.27e-62] + [-0.0270075410959935403852381715027138965505150326560663175415368 +/- 5.27e-62]*I
```

## Errors

- `E_NO_CERTIFIED_METHOD`: evaluate of a q+1Fq derivative node at |z| ≥ 1 (use pfq_parameter_derivative)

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
