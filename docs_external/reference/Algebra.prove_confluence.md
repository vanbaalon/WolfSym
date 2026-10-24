# Algebra.prove_confluence

> `A.prove_confluence()`  
> a proof of confluence for all labels of the indexed families: {proved, method, reason}.

*Module:* `wolfsymb`

## Details

- Lie-type algebras: every pair of families has one bracket template [X, Y] = X Y − s Y X (s = ±1) with plain label variables and a right-hand side linear in the generators plus scalars; no word rules, no Ore generators, characteristic 0. The templates define a Lie superalgebra (odd families are those with s = −1 among themselves), and the normal forms are its PBW monomials exactly when the brackets are graded antisymmetric and satisfy the graded Jacobi identity (Bergman's diamond lemma).
- Both conditions are checked with symbolic labels. Coefficients are polynomials times products of delta(linear form); each polynomial must vanish on the subspace where its deltas fire (solved for the labels and expanded). The condition is sufficient, so `proved` is never wrong; `reason` says what was not established.
- Skew relations X Y = λ Y X with no further terms (q-commuting variables) are confluent outright.
- Other algebras (word rules, general λ with extra terms, quadratic right-hand sides) report `proved: False` with the reason; `check_confluence` remains the test for them.

## Examples

### Basic examples

```python
virasoro_algebra().prove_confluence()
```
```text
= {'proved': True, 'method': 'graded Jacobi identity', 'reason': ''}
```

```python
algebra(['psi(i)'], ['anticomm(psi(i), psi(j)) = delta(i - j)']).prove_confluence()
```
```text
= {'proved': True, 'method': 'graded Jacobi identity', 'reason': ''}
```

### Possible issues

A central term that is not antisymmetric is refused:


```python
algebra(['L(m)'], ['comm(L(m), L(n)) = (m - n)*L(m + n) + c*m^2*delta(m + n)']).prove_confluence()
```
```text
= {'proved': False, 'method': 'graded Jacobi identity', 'reason': 'the bracket of L is not graded antisymmetric'}
```

## Algorithms and credits

- G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. 29 (1978) 178–218. Poincaré–Birkhoff–Witt for Lie superalgebras: V. G. Kac, *Lie superalgebras*, Adv. Math. 26 (1977) 8–96.

## Related functions

[`Algebra.check_confluence`](Algebra.check_confluence.md) · [`virasoro_algebra`](virasoro_algebra.md) · [`lie_algebra`](lie_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
