# Algebra.check_confluence

> `A.check_confluence(max_degree=6, label_range=3)`  
> reduces every critical overlap two ways and reports whether normal forms are unique: {confluent, checked, failures, complete, added, proved, proof}.

*Module:* `wolfsymb`

## Details

- Critical words: overlaps and inclusions of word rules up to `max_degree` letters, and, for exchange relations, triples X Y Z of generators where both X Y and Y Z rewrite, with family labels in [−label_range, label_range].
- For algebras with Ore generators it also checks that each rule is compatible with their action, comparing lhs·c and rhs·c for test coefficients c = v, v², 1/(v + 1).
- `failures` lists the word and its two different normal forms (at most 20); `complete` is False when a critical word exceeded `max_degree`.
- By Bergman's diamond lemma, resolving all critical overlaps proves uniqueness for finitely many word rules. For indexed families the check is bounded by the label window, so it is a test; `proved` is then True only when `prove_confluence()` establishes confluence for all labels. `proof` names the argument: "all critical overlaps (finitely many generators)", "graded Jacobi identity" or "skew relations".
- For a Lie algebra, failure of confluence on a triple means the brackets violate the Jacobi identity.
- To add the missing rules, build the algebra with `complete=True` (bounded Knuth–Bendix completion).

## Examples

### Basic examples

```python
virasoro_algebra().check_confluence()
```
```text
= {'confluent': True, 'checked': 35, 'complete': True, 'failures': [], 'added': [], 'proved': True, 'proof': 'graded Jacobi identity'}
```

```python
A = algebra(['x', 'y'], ['x*y = y', 'y*x = x'])
A.check_confluence()['failures']
```
```text
= [{'word': [x, y, x], 'first': x, 'second': ncmul(x, x)}, {'word': [y, x, y], 'first': y, 'second': ncmul(y, y)}]
```

### Options

```python
virasoro_algebra().check_confluence(label_range=2)['checked']
```
```text
= 10
```

```python
B = algebra(['a', 'b'], ['a*a = b', 'b*a = a*b'])
B.check_confluence(max_degree=4, label_range=1)
```
```text
= {'confluent': True, 'checked': 2, 'complete': True, 'failures': [], 'added': [], 'proved': True, 'proof': 'all critical overlaps (finitely many generators)'}
```

### Applications

Brackets that violate the Jacobi identity are detected:


```python
bad = lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'z', ('z', 'x'): 'y'})
bad.check_confluence()['confluent']
```
```text
= False
```

```python
lie_algebra(['x', 'y', 'z'], {('x', 'y'): 'z', ('y', 'z'): 'x', ('z', 'x'): 'y'}).check_confluence()['confluent']
```
```text
= True
```

A relation incompatible with the shift S u = (u + I) S:


```python
algebra(['S'], ['S*S = 1'], ore={'S': ('u', I)}).check_confluence()['failures']
```
```text
= [{'word': [S, S], 'first': u + 2 * I, 'second': u}]
```

### Properties and relations

Completion makes the system confluent:


```python
C = algebra(['x', 'y'], ['x*y = y', 'y*x = x'], complete=True)
C.rules
```
```text
= [([x, y], y), ([y, x], x), ([x, x], x), ([y, y], y)]
```

```python
C.check_confluence()['confluent']
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `max_degree` | int | `6` | Check every critical overlap up to ``max_degree`` (family labels in [-label_range, label_range]); returns {confluent, checked, failures, complete, proved, proof}. |
| `label_range` | int | `3` | Largest absolute value of the integer labels of indexed generator families that are tried when overlaps are checked: labels run over [-label_range, label_range] (default 3), so the check on an indexed family is a finite window test, not a proof. |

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

[`algebra`](algebra.md) · [`Algebra.rules`](Algebra.rules.md) · [`lie_algebra`](lie_algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
