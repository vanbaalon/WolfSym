# NCElement.terms

> `e.terms()`  
> the terms of e as a list of (word as a list of generators, coefficient), largest word first.

*Module:* `wolfsymb`

## Details

- Each word is the list of generator names of a normal-ordered monomial (the order fixed by the algebra's rewriting rules); the empty word is the scalar part.
- Coefficients are expressions in the algebra's parameters, so `terms()` is the way to read a result without parsing its printed form.

## Examples

### Basic examples

```python
(a**2 * ad**2).terms()
```
```text
= [([ad, ad, a, a], 1), ([ad, a], 4), ([], 2)]
```

```python
(symbol('h') * a * ad).terms()
```
```text
= [([ad, a], h), ([], h)]
```

## Related functions

[`NCElement`](NCElement.md) · [`NCElement.to_expr`](NCElement.to_expr.md) · [`Algebra.rules`](Algebra.rules.md)

## Guides

[Commutative quotients and noncommutative algebras](guide-algebras.md)
