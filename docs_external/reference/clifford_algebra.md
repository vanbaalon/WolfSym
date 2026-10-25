# clifford_algebra

> `clifford_algebra(metric, name="g")`  
> the Clifford algebra {g_i, g_j} = 2·metric[i][j] on generators g0, g1, ….

*Module:* `wolfsymb`

## Details

- `metric` is a symmetric matrix (nested lists of numbers, expressions or strings); only the upper triangle is read.
- Normal-ordered words are products g_{i1} g_{i2} … with increasing indices.

## Definition

$\gamma_i\gamma_j + \gamma_j\gamma_i = 2\,\eta_{ij}$.

## Examples

### Basic examples

```python
Cl = clifford_algebra([[1, 0], [0, -1]])
Cl.g1 * Cl.g0
```
```text
= -g0**g1
```

```python
Cl.g1 * Cl.g1
```
```text
= -1
```

```python
(Cl.g0 * Cl.g1)**2
```
```text
= 1
```

### Scope

A symbolic metric


```python
S = clifford_algebra([['m', 0], [0, 'm']])
S.g0 * S.g0
```
```text
= m
```

### Options

```python
Ce = clifford_algebra([[1, 0], [0, -1]], name='e')
Ce.e1 * Ce.e0
```
```text
= -e0**e1
```

### Applications

Dirac matrices in 4d, mostly-minus metric; gamma5 = I g0 g1 g2 g3 squares to 1


```python
D4 = clifford_algebra([[1,0,0,0],[0,-1,0,0],[0,0,-1,0],[0,0,0,-1]])
g5 = I * D4.g0 * D4.g1 * D4.g2 * D4.g3
g5 * g5
```
```text
= 1
```

```python
anticommutator(g5, D4.g2)
```
```text
= 0
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `name` | str | `'g'` | the display name of the result |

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

[`grassmann_algebra`](grassmann_algebra.md) · [`anticommutator`](anticommutator.md) · [`algebra`](algebra.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
