# NCElement

> `NCElement`  
> an element of a noncommutative algebra: a sum of coefficient × word, always in normal form.

*Module:* `wolfsymb`

## Details

- Arithmetic: `+`, `-`, `*` (noncommutative), `/` by a scalar, `**` by a nonnegative integer; Python scalars and expressions are coefficients. `^` raises TypeError (it is not a power in Python).
- `==` compares normal forms, so it decides equality in the algebra when the rewriting system is confluent (see `Algebra.check_confluence`).
- Printed with `**` for the ordered product and `^` for powers of one generator; `to_text("mathematica")` gives Mathematica input, `to_expr()` a WolfSymb expression with `ncmul`.
- Other members: `terms()`, `is_zero()`, `len(e)` (number of terms), `commutator(b)`, `algebra`.

## Definition

An algebra with generators $X_1,\ldots,X_n$ (and indexed families $L_m$) over
$K = \mathbb{Q}(i)(\text{parameters})$ or $\mathbb{F}_p$ is the free algebra modulo the two-sided ideal of
the relations. Elements are finite sums $\sum_w c_w\,w$ of words with coefficients on the left. Each
relation is oriented as a rewrite rule $w \to r$ with $r$ smaller than $w$ in the degree-lexicographic
word order (generators ordered by declaration, then by labels), and the normal form is the irreducible
representative. Ore generators $X$ act on coefficients by $X\,c = \sigma(c)\,X + \delta(c)$ with
$\sigma$ a shift $v \mapsto v + h$ or the identity and $\delta$ zero or $d/dv$.

## Examples

### Basic examples

```python
a * ad
```
```text
= ad**a + 1
```

```python
(a * ad)**2
```
```text
= ad^2**a^2 + 3*ad**a + 1
```

```python
(a * ad) / 2 - ad * a
```
```text
= -(1/2)*ad**a + 1/2
```

### Properties and relations

```python
a * ad - ad * a == 1
```
```text
= True
```

```python
len(a**2 * ad**2)
```
```text
= 3
```

```python
(a * ad - ad * a - 1).is_zero()
```
```text
= True
```

### Possible issues

```python
# raises: use ** for powers
a ^ 2
```
```text
! TypeError: use ** for powers (^ is not exponentiation in Python)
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

[`algebra`](algebra.md) · [`NCElement.terms`](NCElement.terms.md) · [`NCElement.to_expr`](NCElement.to_expr.md) · [`commutator`](commutator.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
