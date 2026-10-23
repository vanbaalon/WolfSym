# lie_algebra

> `lie_algebra(generators, brackets)`  
> the universal enveloping algebra of a Lie algebra, with PBW normal ordering.

*Module:* `wolfsymb`

## Details

- `brackets` maps pairs of generator names to the bracket [x, y] as text or an expression; pairs not given commute.
- Normal-ordered words are ordered monomials in the declared order of the generators, which form a basis by the Poincaré–Birkhoff–Witt theorem when the brackets satisfy the Jacobi identity. `check_confluence` detects brackets that do not.

## Definition

$U(\mathfrak g) = T(\mathfrak g)/(x\otimes y - y\otimes x - [x,y])$; basis $x_1^{k_1}\cdots x_n^{k_n}$.

## Examples

### Basic examples

```python
s = lie_algebra(['e', 'f', 'h'], {('e', 'f'): 'h', ('h', 'e'): '2*e', ('h', 'f'): '-2*f'})
s.h * s.e
```
```text
= e**h + 2*e
```

```python
s.f * s.e * s.h
```
```text
= e**f**h - h^2
```

### Applications

```python
Cas = s.e*s.f + s.f*s.e + s.h*s.h/2
commutator(Cas, s.e)
```
```text
= 0
```

so(3): [x, y] = z and cyclic


```python
so3 = lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'x', ('z', 'x'): 'y'})
so3.z * so3.y * so3.x
```
```text
= x**y**z - z^2 + y^2 - x^2
```

### Possible issues

Brackets violating Jacobi give a non-confluent system:


```python
lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'z', ('z', 'x'): 'y'}).check_confluence()['confluent']
```
```text
= False
```

## Algorithms and credits

- Poincaré–Birkhoff–Witt theorem (ordered monomials form a basis of the universal enveloping
  algebra): H. Poincaré (1900); G. Birkhoff, *Representability of Lie algebras and Lie groups by
  matrices*, Ann. Math. 38 (1937) 526–532, [doi:10.2307/1968569](https://doi.org/10.2307/1968569);
  E. Witt, *Treue Darstellung Liescher Ringe*, J. Reine Angew. Math. 177 (1937) 152–160,
  [doi:10.1515/crll.1937.177.152](https://doi.org/10.1515/crll.1937.177.152).

- Word rules are matched with an Aho–Corasick automaton: A. V. Aho, M. J. Corasick, *Efficient string
  matching: an aid to bibliographic search*, Comm. ACM 18 (1975) 333–340,
  [doi:10.1145/360825.360855](https://doi.org/10.1145/360825.360855).
- Uniqueness of normal forms when every critical overlap resolves (the criterion `check_confluence`
  tests): G. M. Bergman, *The diamond lemma for ring theory*, Adv. Math. 29 (1978) 178–218,
  [doi:10.1016/0001-8708(78)90010-5](https://doi.org/10.1016/0001-8708(78)90010-5).
- Completion (`complete=True`): D. E. Knuth, P. B. Bendix, *Simple word problems in universal
  algebras*, in J. Leech (ed.), Computational Problems in Abstract Algebra, Pergamon (1970) 263–297.
  WolfSymb's completion is bounded by a word degree and a number of new rules.
- Ore extensions (shift and derivation generators): O. Ore, *Theory of non-commutative polynomials*,
  Ann. Math. 34 (1933) 480–508, [doi:10.2307/1968173](https://doi.org/10.2307/1968173).

## Related functions

[`commutator`](commutator.md) · [`Algebra.check_confluence`](Algebra.check_confluence.md) · [`algebra`](algebra.md) · [`virasoro_algebra`](virasoro_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
