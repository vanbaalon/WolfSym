# weyl_algebra

> `weyl_algebra()`  
> the oscillator (Weyl) algebra with [a, ad] = 1; normal ordering puts ad before a.
>
> `weyl_algebra(modes=True, hbar=1, names=("ad", "a"))`  
> uses mode families ad(i), a(i) with [a(i), ad(j)] = hbar·δ_ij, a symbolic ħ, or other names.

*Module:* `wolfsymb`

## Details

- The generators are declared (creation, annihilation), so normal-ordered words are ad^m a^n (Wick normal order).
- The Weyl algebra in operator form is `differential_algebra` (D·x = x·D + 1).

## Definition

$[a, a^\dagger] = \hbar$; with modes $[a_i, a_j^\dagger] = \hbar\,\delta_{ij}$, $[a_i, a_j] = [a_i^\dagger, a_j^\dagger] = 0$.

## Examples

### Basic examples

```python
W = weyl_algebra()
W.a * W.ad
```
```text
= ad**a + 1
```

```python
W.a**2 * W.ad**2
```
```text
= ad^2**a^2 + 4*ad**a + 2
```

```python
commutator(W.a, W.ad**3)
```
```text
= 3*ad^2
```

### Options

```python
Wh = weyl_algebra(hbar=symbol('h'))
Wh.a * Wh.ad
```
```text
= ad**a + h
```

```python
Wm = weyl_algebra(modes=True)
Wm.a(1) * Wm.ad(1), Wm.a(1) * Wm.ad(2)
```
```text
= (ad(1)**a(1) + 1, ad(2)**a(1))
```

```python
X = weyl_algebra(names=('x', 'p'), hbar=I)
X.p * X.x
```
```text
= x**p + I
```

### Applications

The number operator N = ad a counts quanta: [N, ad^k] = k ad^k


```python
N = W.ad * W.a
commutator(N, W.ad**3)
```
```text
= 3*ad^3
```

## Options

| Option | Type | Default | Meaning |
|---|---|---|---|
| `modes` | bool | `False` | With ``modes=True`` the generators are families ad(i), a(i) with [a(i), ad(j)] = hbar*delta(i - j). |
| `hbar` |  | `1` | Value of the commutator [a, ad] (default 1), a number, string or expression. |
| `names` |  | `"('ad', 'a')"` | Pair of generator names (creation, annihilation) used for the oscillator (default ('ad', 'a')); with modes=True they become the families name(i). |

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

[`differential_algebra`](differential_algebra.md) · [`q_oscillator`](q_oscillator.md) · [`algebra`](algebra.md) · [`commutator`](commutator.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
