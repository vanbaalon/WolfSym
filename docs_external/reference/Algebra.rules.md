# Algebra.rules

> `A.rules`  
> the word rules as (left-hand word as a list of generators, right-hand side).

*Module:* `wolfsymb`

## Details

- Exchange relations (commutators, anticommutators, `X*Y = q*Y*X + R`, family templates) are instantiated on demand and do not appear here; only rules on concrete words do, including those added by completion.

## Examples

### Basic examples

```python
algebra(['x', 'y'], ['x*y*x = y', 'y*y = 1']).rules
```
```text
= [([x, y, x], y), ([y, y], 1)]
```

```python
weyl_algebra().rules
```
```text
= []
```

### Scope

```python
algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True).rules
```
```text
= [([x, y], y), ([y, x], x), ([x, x], x), ([y, y], y)]
```

## Algorithms and credits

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

[`Algebra.check_confluence`](Algebra.check_confluence.md) · [`NCElement.terms`](NCElement.terms.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
