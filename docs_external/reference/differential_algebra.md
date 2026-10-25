# differential_algebra

> `differential_algebra(var="x", name="D")`  
> differential operators with D·f(x) = f(x)·D + f′(x).

*Module:* `wolfsymb`

## Details

- D is an Ore derivation, so any coefficient that `diff` can differentiate is allowed (rational functions, sin, exp, …).
- With polynomial coefficients this is the Weyl algebra in operator form.

## Definition

$D\,f(x) = f(x)\,D + f'(x)$.

## Examples

### Basic examples

```python
D = differential_algebra('x')
D.D * x
```
```text
= x*D + 1
```

```python
D.D**2 * x**2
```
```text
= x^2*D^2 + 4 * x*D + 2
```

```python
D.D * sin(x)
```
```text
= sin(x)*D + cos(x)
```

### Options

```python
y = symbol('y')
Dy = differential_algebra(var=y, name='E')
Dy.E * y**2
```
```text
= y^2*E + 2 * y
```

### Applications

Euler operator x D: [D, x D] = D


```python
commutator(D.D, x * D.D)
```
```text
= D
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `var` |  | `'x'` | the variable |
| `name` | str | `'D'` | the display name of the result |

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

[`shift_algebra`](shift_algebra.md) · [`weyl_algebra`](weyl_algebra.md) · [`diff`](diff.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
