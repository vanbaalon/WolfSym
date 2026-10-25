# shift_algebra

> `shift_algebra(var="u")`  
> shift operators S·f(u) = f(u + I)·S with the inverse Si (S·Si = Si·S = 1).
>
> `shift_algebra(var, step=h, inverse=True, name="S")`  
> uses the step h, drops the inverse, or renames S (the inverse is name + "i").

*Module:* `wolfsymb`

## Details

- S and Si are Ore generators: coefficients are rational functions of `var` (and parameters), moved to the left with the shift. This is the setting of Baxter and QSC finite-difference equations, where f^± = f(u ± i/2) and f^[±2] = f(u ± i).
- To use Zhukovsky variables as coefficients, build the operators with `algebra(..., ore=..., coefficients=R)`.

## Definition

$S\,f(u) = f(u + h)\,S$, $S^{-1} f(u) = f(u - h)\,S^{-1}$, default $h = i$.

## Examples

### Basic examples

```python
S = shift_algebra('u')
S.S * u
```
```text
= (u + I)*S
```

```python
S.Si * u**2
```
```text
= (u^2 - 2 * I * u - 1)*Si
```

```python
S.S**2 * u
```
```text
= (u + 2 * I)*S^2
```

### Scope

```python
S.S * (1/u)
```
```text
= ((u - I) / (u^2 + 1))*S
```

A Baxter-type operator acting on u:


```python
(S.S + S.Si - 2) * u**2
```
```text
= (u^2 + 2 * I * u - 1)*S + (u^2 - 2 * I * u - 1)*Si - 2 * u^2
```

### Options

```python
(lambda A: A.S * u)(shift_algebra('u', step=1))
```
```text
= (u + 1)*S
```

```python
T = shift_algebra('x', step=1, inverse=False, name='T')
T.T * symbol('x')
```
```text
= (x + 1)*T
```

### Properties and relations

```python
S.S * S.Si
```
```text
= 1
```

```python
S.check_confluence()['confluent']
```
```text
= True
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `step` |  | `None` | Shift size in S*f(u) = f(u + step)*S, an expression (default None, meaning the imaginary unit I). |
| `inverse` | bool | `True` | Shift operators: S*f(u) = f(u + step)*S (step = I by default), with the inverse ``Si`` (S*Si = Si*S = 1) unless ``inverse=False``. |
| `name` | str | `'S'` | the display name of the result |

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

[`differential_algebra`](differential_algebra.md) · [`algebra`](algebra.md) · [`quotient_ring`](quotient_ring.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
